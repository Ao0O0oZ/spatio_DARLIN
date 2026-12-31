"""The CLI checks every selected sample before writing analysis outputs."""

import gzip
import sys
from pathlib import Path

import pytest
import yaml

from spatio_darlin import cli, native
from spatio_darlin.config import load_config
from spatio_darlin.preflight import PREVIEW, _fastq, _matrix, _positions, preflight

CONFIG = Path(__file__).resolve().parents[1] / "config.yaml"


@pytest.fixture
def raw():
    return yaml.safe_load(CONFIG.read_text())


def write(tmp_path, raw):
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(raw))
    return path


def zipped(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as stream:
        stream.write(data)


def test_no_fallback(tmp_path, raw):
    path = write(tmp_path, raw)
    config = load_config(path)
    assert config["paths"]["barcode_reference"] == tmp_path / "resources/barcode"
    assert config["paths"]["allele_bank"] == tmp_path / "resources/allele_bank"
    raw["paths"].pop("barcode_reference")
    raw["paths"].pop("allele_bank")
    with pytest.raises(ValueError) as error:
        load_config(write(tmp_path, raw))
    assert "paths.barcode_reference" in str(error.value)
    assert "paths.allele_bank" in str(error.value)


@pytest.mark.parametrize(
    "key, value",
    [
        ("cutadapt.threads", True),
        ("spatial_barcode.barcode_type", "V3"),
        ("output.keep_intermediate", "false"),
        ("barcode_qc.error_rate", 1.1),
        ("spatial.um_per_pixel", float("nan")),
        ("spatial.sample_um_per_pixel", {"a": 0}),
        ("integration.iterations", 0),
        ("paths.fastq", ""),
        ("paths.barcode_referance", "typo"),
    ],
)
def test_bad_parameter(tmp_path, raw, key, value):
    section, field = key.split(".")
    raw[section][field] = value
    with pytest.raises(ValueError, match=key):
        load_config(write(tmp_path, raw))


@pytest.mark.parametrize("text", ["samples: [", "samples: [a]\nsamples: [b]", "null"])
def test_invalid_yaml_has_no_traceback(tmp_path, text, monkeypatch, capsys):
    path = tmp_path / "config.yaml"
    path.write_text(text)
    monkeypatch.setattr(sys, "argv", ["spatio-darlin", "check", "--config", str(path)])
    with pytest.raises(SystemExit) as error:
        cli.main()
    assert error.value.code == 2
    message = capsys.readouterr().err
    assert str(path) in message and "Traceback" not in message


def test_all_samples_checked_before_output(tmp_path, raw, monkeypatch, capsys):
    raw["samples"] = ["first", "last"]
    raw["loci"] = ["CA"]
    raw["matrix"]["cellbin"] = False
    for key in ("allele_bank", "rna", "segmentation"):
        del raw["paths"][key]
    path = write(tmp_path, raw)
    references = tmp_path / raw["paths"]["barcode_reference"]
    references.mkdir(parents=True)
    for f in ("BCV2ABbcs.fa", "BCV2AB.Sk8.kmerfile", "barcode-index.txt"):
        (references / f).touch()
    for method in ("check_decoder", "check_index"):
        monkeypatch.setattr(native.kernel(), method, lambda _: None)
    for name in raw["samples"]:
        zipped(tmp_path / "data/images" / f"{name}-HE.txt.gz", "2" * 18)
        for mate in (1, 2):
            zipped(tmp_path / "data/lineage" / f"{name}_CA_R{mate}.fq.gz", "@r\nAC\n+\nII\n")
    output = tmp_path / "results"
    args = ["spatio-darlin", "check", "--config", str(path)]
    monkeypatch.setattr(sys, "argv", args)
    cli.main()
    assert "passed" in capsys.readouterr().out
    assert not output.exists()
    zipped(tmp_path / "data/lineage/last_CA_R2.fq.gz", "@wrong\nAC\n+\nII\n")
    args[1] = "run"
    with pytest.raises(SystemExit) as error:
        cli.main()
    assert error.value.code == 2
    message = capsys.readouterr().err
    assert "last_CA" in message and "IDs differ" in message
    assert not output.exists()


def test_aggregate_missing_inputs(tmp_path, raw):
    cfg = load_config(write(tmp_path, raw))
    with pytest.raises(ValueError) as error:
        preflight(cfg)
    msg = str(error.value)
    for expected in (
        "BCV2ABbcs.fa",
        "barcode-index.txt",
        "allele_bank_Gr_CA",
        "HE.txt",
        "L0927_Brain_TA",
        "barcodes_pos.tsv.gz",
        "all_barcode_num.txt",
    ):
        assert expected in msg


def test_standalone_barcode_qc_checks_prior_outputs_only(tmp_path, raw):
    raw["paths"] = {"output": "out"}
    cfg = load_config(write(tmp_path, raw), stage="barcode-qc")
    d = tmp_path / "out/L0927_Brain/intermediate/CA/molecules"
    zipped(d / "molecules.tsv.gz", "bad\tcolumns\n")
    (d / "lengths.tsv").write_text("length\treads\n2\t3\n")
    with pytest.raises(ValueError, match="missing columns"):
        preflight(cfg, "barcode-qc", locus="CA")
    zipped(d / "molecules.tsv.gz", "spot\tumi\tbarcode\treads\ns\tu\tAA\t3\n")
    preflight(cfg, "barcode-qc", locus="CA")


def test_bad_fastq_coordinates_and_matrix(tmp_path):
    for mate in (1, 2):
        zipped(tmp_path / f"s_CA_R{mate}.fastq.gz", "@r\nAC\n+\nI\n")
    with pytest.raises(ValueError, match="invalid FASTQ"):
        _fastq(tmp_path / "s_CA", "s", "CA")
    path = tmp_path / "barcodes_pos.tsv.gz"
    zipped(path, "cell1\t5\t6\ncell1\t5\t6\n")
    with pytest.raises(ValueError, match="duplicate"):
        _positions(path)
    zipped(tmp_path / "features.tsv.gz", "gene1\tgene1\tGene Expression\n")
    zipped(tmp_path / "barcodes.tsv.gz", "cell1\n")
    zipped(
        tmp_path / "matrix.mtx.gz",
        "%%MatrixMarket matrix coordinate integer general\n2 1 1\n1 1 3\n",
    )
    with pytest.raises(ValueError, match="matrix dimensions"):
        _matrix(tmp_path, rna=True)


def test_rust_checks_input_formats(tmp_path):
    (tmp_path / "BCV2ABbcs.fa").write_text("wrong\n")
    with pytest.raises(ValueError, match="FASTA"):
        native.kernel().check_decoder(tmp_path)
    path = tmp_path / "bad.txt"
    path.write_text("header\ninvalid\n")
    with pytest.raises(ValueError, match="optical index"):
        native.kernel().check_index(path)
    with pytest.raises(ValueError, match="HE.txt"):
        native.kernel().check_chip(path, PREVIEW)
    with pytest.raises(ValueError, match="spot and cell"):
        native.kernel().check_segmentation(path, PREVIEW)


def test_large_input_checks_stop_at_preview(tmp_path):
    chip = tmp_path / "HE.txt.gz"
    zipped(chip, ("2" * 18 + "\n") * PREVIEW + "invalid\n")
    native.kernel().check_chip(chip, PREVIEW)
    with pytest.raises(ValueError, match="HE.txt"):
        native.kernel().check_chip(chip, PREVIEW + 1)

    segmentation = tmp_path / "all_barcode_num.txt"
    segmentation.write_text("L1_1\tcell1\n" * PREVIEW + "invalid\n")
    native.kernel().check_segmentation(segmentation, PREVIEW)
    with pytest.raises(ValueError, match="spot and cell"):
        native.kernel().check_segmentation(segmentation, PREVIEW + 1)

    for mate in (1, 2):
        zipped(tmp_path / f"s_CA_R{mate}.fastq.gz", "@r\nAC\n+\nII\n" * PREVIEW + "invalid\n")
    _fastq(tmp_path / "s_CA", "s", "CA")
    zipped(tmp_path / "features.tsv.gz", "g\tg\tGene Expression\n" * PREVIEW + "invalid\n")
    labels = "".join(f"cell{i}\n" for i in range(PREVIEW))
    zipped(tmp_path / "barcodes.tsv.gz", labels + "cell0\n")
    zipped(
        tmp_path / "matrix.mtx.gz",
        "%%MatrixMarket matrix coordinate integer general\n"
        "100000 100000 100000\n" + "1 1 1\n" * PREVIEW + "invalid\n",
    )
    _matrix(tmp_path, rna=True)

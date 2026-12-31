"""Rust kernels on small synthetic molecule tables and segmentation maps."""

import gzip
from pathlib import Path

import pytest
from scipy.io import mmread

from spatio_darlin import _spatio_matrix as native
from spatio_darlin.native import load_molecules
from spatio_darlin.workflow import preprocess


def test_missing_references_fail_before_trimming(tmp_path):
    config = {"paths": {"barcode_reference": tmp_path}}
    with pytest.raises(ValueError, match="spatial_barcode"):
        preprocess(config, "slide", "CA")
    config["spatial_barcode"] = {"barcode_type": "V2"}
    with pytest.raises(FileNotFoundError, match="BCV2ABbcs.fa"):
        preprocess(config, "slide", "CA")


def source(tmp_path):
    features = tmp_path / "features.tsv"
    positions = tmp_path / "pos.tsv"
    molecules = tmp_path / "molecules.tsv"
    features.write_text("AA\tAA\tLineage Barcode\nGG\tGG\tLineage Barcode\n")
    positions.write_text("p\t0\t0\t0\t0\nq\t0\t0\t0\t1\nr\t0\t0\t1\t0\n")
    molecules.write_text(
        "p\tu1\tAA\t15\np\tu2\tAA\t12\nq\tu1\tAA\t20\nr\tu1\tGG\t12\nx\tu3\tGG\t20\n"
    )
    return molecules, features, positions


def test_spot_and_cell_counts(tmp_path):
    segmentation = tmp_path / "map"
    segmentation.write_text("L1_0\tc2\nL1_0\tc1\nL1_1\tc2\nL1_2\tc3\n")
    assert native.matrices(*source(tmp_path), tmp_path, segmentation) == (3, 1, 3, 2)
    spot = mmread(tmp_path / "level_1/matrix.mtx.gz").tocoo()
    assert spot.shape == (2, 4315785)
    assert list(zip(spot.row, spot.col, spot.data, strict=True)) == [
        (0, 0, 2),
        (0, 1, 1),
        (1, 3, 1),
    ]
    cell = tmp_path / "cellbin"
    assert mmread(cell / "matrix.mtx.gz").toarray().tolist() == [[3, 2, 0], [0, 0, 0]]
    with gzip.open(cell / "barcodes.tsv.gz", "rt") as f:
        assert f.read().splitlines() == ["c2", "c1", "c3"]


def test_spot_only_and_invalid_positions(tmp_path):
    args = source(tmp_path)
    assert native.matrices(*args, tmp_path, None) == (3, 1, 0, 0)
    assert not (tmp_path / "cellbin").exists()
    args[2].write_text("p\t0\t0\t51\t0\n")
    with pytest.raises(ValueError, match="invalid chip coordinates"):
        native.matrices(*args, tmp_path, None)


def test_no_mapped_molecules(tmp_path):
    args = source(tmp_path)
    args[2].write_text("")
    assert native.matrices(*args, tmp_path, None) == (0, 5, 0, 0)
    assert mmread(tmp_path / "level_1/matrix.mtx.gz").nnz == 0


def test_umi_with_leading_zeros(tmp_path):
    directory = tmp_path / "molecules"
    directory.mkdir()
    with gzip.open(directory / "molecules.tsv.gz", "wt") as f:
        f.write("spot\tumi\tbarcode\treads\np\t001\tAA\t2\n")
    (directory / "lengths.tsv").write_text("length\treads\n2\t3\n")
    raw, lengths = load_molecules(tmp_path)
    assert raw.umi.tolist() == ["001"]
    assert lengths.to_dict() == {2: 3}


def test_read_pairs_with_local_v2_reference(tmp_path):
    reference = Path(__file__).parents[1] / "resources/barcode"
    if not (reference / "BCV2ABbcs.fa").exists():
        pytest.skip("V2 data files are optional for the small tests")
    seq = (reference / "BCV2ABbcs.fa").read_text().splitlines()
    codes = dict(zip(seq[::2], seq[1::2], strict=True))
    u = "TCGTACGTACGT"
    first = codes[">V2Abc1_1"].replace("N", "A")
    read = first + "TACGT" + codes[">V2Abc2_1"] + "CGACTC" + codes[">V2Bbc3_1"]
    r1, r2 = tmp_path / "r1.gz", tmp_path / "r2.gz"
    directory = tmp_path / "molecules"
    directory.mkdir()

    def write(path, records):
        with gzip.open(path, "wt") as f:
            for i, sequence in enumerate(records):
                f.write(f"@{i}\n{sequence}\n+\n{'I' * len(sequence)}\n")

    repeated = first + "TACGT" + codes[">V2Abc2_1"] + "CGACTC" + codes[">V2Bbc2_1"]
    write(r1, [read + u, read + u, read + u[:-1] + "C", read + "A" * 12, repeated + u])
    write(r2, ["AC"] * 5)
    assert native.count_reads(r1, r2, reference, directory, 2) == (5, 1)
    raw, lengths = load_molecules(tmp_path)
    assert raw.values.tolist() == [["V2Abc1_1-V2Abc2_1-V2Bbc3_1", u, "AC", 3]]
    assert lengths.to_dict() == {2: 5}
    write(r2, ["AC"])
    with pytest.raises(ValueError, match="mismatched FASTQ"):
        native.count_reads(r1, r2, reference, directory, 1)

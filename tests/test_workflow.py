"""Exercise the public stages on small files without the vendor distribution."""

import gzip
from pathlib import Path

import dnaio
import pandas as pd

from spatio_darlin.config import load_config, save_config
from spatio_darlin.preprocessing import primer_ends, trim_primers
from spatio_darlin.workflow import integrate_loci, run_clone_qc

CONFIG = Path(__file__).parents[1] / "config.yaml"


def test_trim_preserves_the_matching_pair(tmp_path):
    config = load_config(CONFIG)
    config["paths"].update(fastq=tmp_path, output=tmp_path)
    config["cutadapt"]["threads"] = 1
    primer5, primer3 = primer_ends("CA", config["cutadapt"]["primer_length"])
    insert = "ACGT" * 10
    mates = [
        [insert, insert, insert],
        [primer5 + insert + primer3, insert + primer3, primer5 + insert],
    ]
    for mate, sequences in enumerate(mates, 1):
        with dnaio.open(tmp_path / f"slide_CA_R{mate}.fq.gz", mode="w") as stream:
            for index, seq in enumerate(sequences):
                stream.write(dnaio.SequenceRecord(str(index), seq, "I" * len(seq)))

    outputs = trim_primers(config, "slide", "CA")
    for output in outputs:
        with dnaio.open(output) as stream:
            assert [(read.name, read.sequence) for read in stream] == [("0", insert)]


def test_cell_matrices_to_joint_tables(tmp_path):
    config = load_config(CONFIG)
    config["samples"] = ["slide"]
    config["paths"].update(output=tmp_path, allele_bank=tmp_path)
    config["output"]["save_figures"] = False
    root = tmp_path / "slide"
    save_config(config, "slide")
    assert load_config(root / "config.yaml") == config

    for locus in config["loci"]:
        directory = root / "matrices" / locus
        cellbin = directory / "cellbin"
        cellbin.mkdir(parents=True)
        with gzip.open(cellbin / "matrix.mtx.gz", "wt") as stream:
            stream.write(
                "%%MatrixMarket matrix coordinate integer general\n%\n2 3 2\n1 1 2\n2 2 1\n"
            )
        with gzip.open(cellbin / "features.tsv.gz", "wt") as stream:
            stream.write("AAA\nCCC\n")
        with gzip.open(cellbin / "barcodes.tsv.gz", "wt") as stream:
            stream.write("cell_1\ncell_2\ncell_3\n")
        (directory / "alleles.tsv").write_text("barcode\tallele\nAAA\tx\nCCC\t\n")
        with gzip.open(tmp_path / f"allele_bank_Gr_{locus}.csv.gz", "wt") as stream:
            stream.write("allele,normalized_count,sample_count\nx,0,0\n")
        run_clone_qc(config, "slide", locus)

    qc = pd.read_csv(root / "qc/clone_qc.tsv", sep="\t")
    assert qc.loc[qc.stage == "detected", "cells"].tolist() == [2, 2, 2]
    cells, clones = integrate_loci(config, "slide")
    assert cells.cell_id.tolist() == ["slide_cell_1"]
    assert clones.joint_clone_id.tolist() == ["CA_x@RA_x@TA_x"]
    assert pd.read_csv(root / "summary.tsv", sep="\t").iloc[0].tolist() == ["slide", 3, 1, 1]


def test_spatial_export_aligns_rna_and_image(tmp_path):
    import anndata as ad
    import numpy as np
    import tifffile
    from scipy.sparse import csr_matrix

    from spatio_darlin.spatial import export_anndata

    config = load_config(CONFIG)
    config["paths"].update(output=tmp_path, rna=tmp_path, images=tmp_path, segmentation=tmp_path)
    config["spatial"].update(
        sample_um_per_pixel={"slide": 0.34}, hires_max_size=20, lowres_max_size=10
    )
    root = tmp_path / "slide"
    joint = root / "clones/joint"
    joint.mkdir(parents=True)
    (joint / "cells.tsv").write_text(
        "cell_id\tcell_bc\tjoint_clone_id\tjoint_allele_num\n"
        "slide_a\ta\tCA_x@RA_y\t2\nslide_b\tb\tCA_x@RA_y\t2\n"
    )
    for locus in config["loci"]:
        folder = root / "clones" / locus
        folder.mkdir()
        (folder / "cells.tsv").write_text(
            "cell_bc\tbarcode\tallele\tis_dominant\n"
            "a\tAAA\tx\tTrue\na\tCCC\ty\tFalse\nc\tGGG\tz\tFalse\n"
        )

    obs = pd.DataFrame({"annotation": ["glia", "neuron"]}, index=["slide_c", "slide_a"])
    obs.index.name = "cell_bc"
    ad.AnnData(csr_matrix([[2, 0], [0, 3]]), obs=obs).write(tmp_path / "slide.h5ad")
    with gzip.open(root / "barcodes_pos.tsv.gz", "wt") as stream:
        stream.write("a\t10\t8\nb\t1\t7\nc\t30\t16\n")
    image = np.zeros((20, 40, 3), dtype="uint8")
    image[8:12, 8:12, 0] = 255
    tifffile.imwrite(tmp_path / "slide-HE.tif", image)

    result = ad.read_h5ad(export_anndata(config, "slide"))
    assert result.obs_names.tolist() == ["slide_c", "slide_a"]
    assert result.obs.annotation.tolist() == ["glia", "neuron"]
    np.testing.assert_array_equal(result.X.toarray(), [[2, 0], [0, 3]])
    assert pd.isna(result.obs.loc["slide_c", "clone_id"])
    assert pd.isna(result.obs.loc["slide_c", "CA_barcode"])
    assigned = result.obs.loc["slide_a"]
    assert assigned.clone_id == "slide|clone_1"
    assert assigned.clone_allele == "slide|CA_x@RA_y"
    assert assigned.clone_size == 2
    for locus in config["loci"]:
        assert assigned[f"{locus}_barcode"] == "AAA"

    spatial = result.uns["spatial"]["slide"]
    xy = np.array([[30, 16], [10, 8]])
    np.testing.assert_array_equal(result.obsm["spatial_px"], xy)
    np.testing.assert_allclose(result.obsm["spatial"], xy * 0.34)
    for key, ratio in [("hires", 0.5), ("lowres", 0.25)]:
        scale = spatial["scalefactors"][f"tissue_{key}_scalef"]
        np.testing.assert_allclose(result.obsm["spatial"] * scale, xy * ratio)
        assert spatial["images"][key][int(8 * ratio), int(10 * ratio), 0] == 255

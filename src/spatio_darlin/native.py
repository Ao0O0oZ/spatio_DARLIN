"""Run the S3000 V2 read and matrix kernels with reusable stage outputs."""

import os
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from .config import log_path, sample_dir, work_dir
from .slide import slide_file


def kernel():
    from . import _spatio_matrix

    return _spatio_matrix


def reference(config):
    if "spatial_barcode" not in config or "barcode_reference" not in config["paths"]:
        raise ValueError("Set spatial_barcode and paths.barcode_reference as shown in config.yaml")
    if config["spatial_barcode"]["barcode_type"] != "V2":
        raise ValueError("The Rust backend supports S3000 V2 only")
    return config["paths"]["barcode_reference"]


def check_read_references(config):
    """Check the read decoder inputs before running both trimming passes."""
    directory = reference(config)
    files = [directory / name for name in ("BCV2ABbcs.fa", "BCV2AB.Sk8.kmerfile")]
    missing = [str(f) for f in files if not f.is_file()]
    if missing:
        raise FileNotFoundError(
            f"Missing files in paths.barcode_reference — {', '.join(missing)}. "
            "Import V2 files with scripts/import_resources.py if needed."
        )


def extract(config, sample, locus):
    work = work_dir(config, sample, locus)
    output = work / "molecules"
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=work) as name:
        stage = Path(name)
        reads, molecules = kernel().count_reads(
            work / "cutadapt/R1.fastq.gz",
            work / "cutadapt/R2.fastq.gz",
            reference(config),
            stage,
            config["spatial_barcode"]["threads"],
        )
        for path in stage.iterdir():
            path.replace(output / path.name)
    log_path(config, sample, locus, "spatial_barcodes").write_text(
        f"trimmed_reads\t{reads}\nraw_molecules\t{molecules}\n"
    )
    return output


def load_molecules(work):
    directory = work / "molecules"
    raw = pd.read_csv(
        directory / "molecules.tsv.gz", sep="\t", dtype={"umi": str}, keep_default_na=False
    )
    lengths = pd.read_csv(directory / "lengths.tsv", sep="\t", index_col="length")["reads"]
    return raw, lengths


def geometry(root):
    """Cache the fixed grid once per sample. Publish complete file pairs."""
    cache = root / "intermediate/chip/s3000-v2"
    files = ("barcodes.tsv.gz", "barcodes_pos.tsv.gz")
    if not all((cache / f).is_file() for f in files):
        cache.mkdir(exist_ok=True, parents=True)
        with TemporaryDirectory(dir=cache) as tmp:
            kernel().geometry_files(tmp)
            for f in files:
                (Path(tmp) / f).replace(cache / f)
    return [cache / f for f in files]


def generate(config, sample, locus):
    root = sample_dir(config, sample)
    work = work_dir(config, sample, locus)
    source = work / "molecules"
    destination = root / "matrices" / locus
    destination.mkdir(exist_ok=True, parents=True)
    cellbin = config["matrix"]["cellbin"]
    if cellbin:
        segmentation = config["paths"]["segmentation"] / sample
    with TemporaryDirectory(dir=work) as tmp:
        stage = Path(tmp)
        positions = stage / "spot_mapping.tsv"
        mapped = kernel().locate(
            slide_file(config, sample, "HE.txt"),
            reference(config) / "barcode-index.txt",
            source / "spatial.tsv",
            positions,
        )
        counts = kernel().matrices(
            source / "out.umi_gene.tsv",
            source / "features.tsv",
            positions,
            stage,
            segmentation / "all_barcode_num.txt" if cellbin else None,
        )
        for f in geometry(root):
            try:
                os.link(f, stage / "level_1" / f.name)
            except OSError:
                shutil.copy2(f, stage / "level_1" / f.name)
        if cellbin:
            shutil.copy2(segmentation / "barcodes_pos.tsv.gz", stage / "cellbin")
        positions.replace(work / positions.name)
        for folder in stage.iterdir():
            target = destination / folder.name
            target.mkdir(exist_ok=True)
            for f in folder.iterdir():
                f.replace(target / f.name)
    keys = ("mapped_barcodes", "spot_nnz", "unmapped_molecules", "cells", "cell_nnz")
    log_path(config, sample, locus, "matrix").write_text(
        "".join(f"{k}\t{v}\n" for k, v in zip(keys, (mapped, *counts), strict=True))
    )
    return destination

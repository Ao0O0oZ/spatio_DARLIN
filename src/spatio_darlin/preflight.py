"""Read-only input checks. Large read and matrix streams are sampled."""

import gzip
import math
import os
import re
import zlib
from itertools import islice

import numpy as np
import pandas as pd

from .config import sample_dir, work_dir
from .native import check_read_references, kernel
from .preprocessing import fastq_pair, primer_ends
from .settings import stages_for
from .slide import slide_source
from .spatial import rna_source

PREVIEW = 32


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _fastq(prefix, sample, locus):
    pair = fastq_pair(prefix.parent, sample, locus)
    with gzip.open(pair[0], "rb") as a, gzip.open(pair[1], "rb") as b:
        for i in range(1, PREVIEW + 1):
            headers = [a.readline(), b.readline()]
            if not any(headers):
                _require(i > 1, "empty FASTQ pair")
                break
            ids = []
            for mate, (file, header) in enumerate(zip((a, b), headers, strict=True), 1):
                where = f"{pair[mate - 1]} record {i}"
                _require(header.startswith(b"@") and header[1:].strip(), f"bad header in {where}")
                ids.append(re.sub(rb"/[12]$", b"", header.split()[0]))
                seq = file.readline().rstrip(b"\r\n")
                sep = file.readline()
                qual = file.readline().rstrip(b"\r\n")
                _require(
                    re.fullmatch(rb"[ACGTNacgtn]+", seq)
                    and sep.startswith(b"+")
                    and len(seq) == len(qual)
                    and min(qual) >= 33
                    and max(qual) <= 126,
                    f"invalid FASTQ in {where}",
                )
            _require(ids[0] == ids[1], f"R1/R2 IDs differ at record {i}")


def _bank(path):
    table = pd.read_csv(path, nrows=PREVIEW, usecols=["allele", "normalized_count", "sample_count"])
    _require(
        len(table) and table.allele.notna().all() and table.allele.is_unique,
        "expected nonempty, unique allele names",
    )
    for col in ("normalized_count", "sample_count"):
        values = pd.to_numeric(table[col])
        _require(np.isfinite(values).all() and (values >= 0).all(), f"invalid {col}")
    _require((table.sample_count % 1 == 0).all(), "sample_count must be integral")


def _positions(path):
    table = pd.read_csv(
        path, sep="\t", header=None, dtype=str, keep_default_na=False, nrows=PREVIEW
    )
    _require(table.shape[1] == 3, "expected cell, x, y columns")
    _require(table[0].is_unique and table[0].ne("").all(), "empty or duplicate cell labels")
    _require(np.isfinite(table.iloc[:, 1:].to_numpy(float)).all(), "invalid cell coordinates")


def _tiff(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as stream:
        header = stream.read(16)
    _require(header[:2] in (b"II", b"MM") and len(header) == 16, "bad TIFF header")
    order = "little" if header[:2] == b"II" else "big"
    version = int.from_bytes(header[2:4], order)
    _require(version in (42, 43), "invalid TIFF version")
    offset = int.from_bytes(header[4:8] if version == 42 else header[8:16], order)
    _require(offset >= (8 if version == 42 else 16), "invalid TIFF directory offset")


def _matrix(directory, *, rna=False):
    """Sample the axes and entries, checking dimensions only up to the preview limit."""
    with gzip.open(directory / "features.tsv.gz", "rt") as f:
        features = [line.rstrip("\r\n").split("\t") for line in islice(f, PREVIEW)]
    _require(
        features and all(row[0] and (not rna or len(row) >= 3) for row in features),
        "bad or empty features.tsv.gz",
    )
    with gzip.open(directory / "barcodes.tsv.gz", "rt") as f:
        labels = [line.rstrip("\r\n") for line in islice(f, PREVIEW)]
    _require(
        labels and all(v and "\t" not in v for v in labels) and len(set(labels)) == len(labels),
        "bad or duplicate barcodes.tsv.gz labels",
    )
    with gzip.open(directory / "matrix.mtx.gz", "rt") as f:
        header = f.readline().lower().split()
        _require(
            header[:3] == ["%%matrixmarket", "matrix", "coordinate"]
            and header[3:] in (["integer", "general"], ["real", "general"]),
            "invalid matrix.mtx.gz header",
        )
        data = (line for line in f if line.strip() and not line.startswith("%"))
        n, m, nnz = map(int, next(data, "").split())
        _require(
            min(n, PREVIEW) == len(features) and min(m, PREVIEW) == len(labels) and nnz >= 0,
            "matrix dimensions disagree with axes",
        )
        seen = 0
        for seen, line in enumerate(islice(data, PREVIEW), 1):
            r, c, v = line.split()
            value = int(v) if header[3] == "integer" else float(v)
            _require(
                1 <= int(r) <= n and 1 <= int(c) <= m and math.isfinite(value) and value >= 0,
                f"bad matrix entry {seen}",
            )
        _require(seen == min(nnz, PREVIEW), "matrix entry count disagrees with header")


def _rna(source):
    if source.is_file():
        import h5py

        with h5py.File(source, "r") as data:
            _require(all(key in data for key in ("X", "obs", "var")), "missing H5AD X, obs or var")
            matrix = data["X"]
            shape = (
                matrix.shape if isinstance(matrix, h5py.Dataset) else matrix.attrs.get("shape", ())
            )
            _require(len(shape) == 2 and min(shape) > 0, "invalid RNA matrix shape")
    else:
        _matrix(source, rna=True)
        metadata = source / "metadata.tsv.gz"
        if metadata.exists():
            _columns(metadata, "cell_bc")


def _columns(path, names):
    table = pd.read_csv(path, sep="\t", nrows=PREVIEW)
    missing = set(names.split()) - set(table)
    _require(not missing, f"missing columns {sorted(missing)}")


def _intermediates(check, config, sample, locus, stage):
    root = sample_dir(config, sample)
    source = work_dir(config, sample, locus) / "molecules"
    clones = root / "clones" / locus
    if stage == "barcode-qc":
        check(source / "molecules.tsv.gz", _columns, "spot umi barcode reads")
        check(source / "lengths.tsv", _columns, "length reads")
    elif stage == "matrix":
        check(source / "spatial.tsv", _columns, "#Type ReadsNum UMI")
        check(source / "features.tsv", _features)
        check(source / "out.umi_gene.tsv", _filtered)
    elif stage == "clone-qc":
        matrix = root / "matrices" / locus
        check(matrix / "cellbin", _matrix)
        check(matrix / "alleles.tsv", _columns, "barcode allele")
    elif stage == "integrate":
        check(
            clones / "alleles.tsv",
            _columns,
            "allele UMI_count sample mouse CB CB_N normalized_count sample_count",
        )
        if config["output"]["save_figures"]:
            check(
                clones / "cells.tsv", _columns, "cell_bc is_dominant is_edited is_rare sample_count"
            )
    elif stage == "export":
        check(clones / "cells.tsv", _columns, "cell_bc barcode allele is_dominant")


def _features(path):
    df = pd.read_csv(path, sep="\t", header=None, nrows=PREVIEW)
    _require(df.shape[1] == 3 and df[0].is_unique, "expected three columns with unique features")


def _filtered(path):
    df = pd.read_csv(path, sep="\t", header=None, nrows=PREVIEW)
    _require(
        df.shape[1] == 4 and not df.isna().any().any() and (df[3] > 0).all(),
        "expected spot, UMI, lineage barcode and read count",
    )


def _output(path):
    while not path.exists():
        path = path.parent
    _require(
        path.is_dir() and os.access(path, os.W_OK | os.X_OK), f"cannot write to directory {path}"
    )


def preflight(config, stage="run", *, sample=None, locus=None):
    """Check all selected inputs before creating any output, collecting independent errors."""
    samples = [sample] if sample else config["samples"]
    loci = [locus] if locus else config["loci"]
    stages = stages_for(config, stage, locus)
    paths = config["paths"]
    errors = []

    def check_slide(name, suffix, validator, *args):
        try:
            path = slide_source(config, name, suffix)
        except FileNotFoundError as exc:
            errors.append(str(exc))
        else:
            check(path, validator, *args)

    def check(path, func, *args):
        try:
            return func(path, *args)
        except (
            OSError,
            ValueError,
            TypeError,
            EOFError,
            KeyError,
            IndexError,
            OverflowError,
            zlib.error,
        ) as exc:
            errors.append(f"{path} — {exc}")
            return None

    if "preprocess" in stages:
        ref = paths["barcode_reference"]
        try:
            check_read_references(config)
        except FileNotFoundError as exc:
            errors.append(str(exc))
        else:
            check(ref, kernel().check_decoder)
        length = config["cutadapt"]["primer_length"]
        for loc in loci:
            if any(len(seq) != length for seq in primer_ends(loc, length)):
                errors.append(f"cutadapt.primer_length exceeds available primer length for {loc}")
    if "matrix" in stages:
        check(paths["barcode_reference"] / "barcode-index.txt", kernel().check_index)
    if "clone-qc" in stages:
        for loc in loci:
            check(paths["allele_bank"] / f"allele_bank_Gr_{loc}.csv.gz", _bank)
    if ("barcode-qc" in stages or "integrate" in stages) and config["output"]["save_figures"]:
        from matplotlib.backend_bases import FigureCanvasBase

        fmt = config["output"]["figure_format"]
        if fmt not in FigureCanvasBase.get_supported_filetypes():
            errors.append(f"Unsupported output.figure_format {fmt!r}")

    for name in samples:
        root = sample_dir(config, name)
        check(root, _output)
        for loc in loci:
            if "preprocess" in stages:
                check(paths["fastq"] / f"{name}_{loc}", _fastq, name, loc)
            _intermediates(check, config, name, loc, stage)
        if "matrix" in stages:
            check_slide(name, "HE.txt", kernel().check_chip, PREVIEW)
        if "export" in stages:
            check_slide(name, "HE.tif", _tiff)
        if ("matrix" in stages and config["matrix"]["cellbin"]) or "export" in stages:
            seg = paths["segmentation"] / name
            check(seg / "barcodes_pos.tsv.gz", _positions)
            if "matrix" in stages:
                check(seg / "all_barcode_num.txt", kernel().check_segmentation, PREVIEW)
            if "export" in stages:
                check(rna_source(paths["rna"], name), _rna)
        if stage == "export":
            check(
                root / "clones/joint/cells.tsv",
                _columns,
                "cell_id cell_bc joint_clone_id joint_allele_num",
            )
    if errors:
        raise ValueError("Input checks failed\n  - " + "\n  - ".join(errors))

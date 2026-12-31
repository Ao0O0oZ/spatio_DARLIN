"""Parameter checks shared by Python callers and the command line."""

from math import isfinite
from pathlib import Path

from .config import LOCUS_NAMES


def stages_for(config, stage, locus):
    if stage not in ("check", "run"):
        return [stage]
    stages = ["preprocess", "barcode-qc", "matrix"]
    if config["matrix"]["cellbin"]:
        stages.append("clone-qc")
        if locus is None:
            stages.append("integrate")
            if config.get("output", {}).get("export_anndata"):
                stages.append("export")
    return stages


def _number(x):
    return type(x) in (float, int) and isfinite(x)


def _text(x):
    return isinstance(x, str) and bool(x.strip()) and "\x00" not in x


def _positive(x):
    return _number(x) and x > 0


RULES = {
    "positive integer": lambda x: type(x) is int and x > 0,
    "nonnegative integer": lambda x: type(x) is int and x >= 0,
    "positive number": _positive,
    "nonnegative number": lambda x: _number(x) and x >= 0,
    "fraction in [0, 1]": lambda x: _number(x) and 0 <= x <= 1,
    "true or false": lambda x: type(x) is bool,
    "V2": lambda x: x == "V2",
    "positive integer or null": lambda x: x is None or (type(x) is int and x > 0),
    "sample to positive scale mapping": lambda x: (
        isinstance(x, dict) and all(_text(k) and _positive(v) for k, v in x.items())
    ),
    "Phred score (0-93)": lambda x: type(x) is int and 0 <= x <= 93,
    "path": _text,
    "figure format": _text,
}
SECTIONS = {
    "paths": dict.fromkeys(
        ["fastq", "images", "rna", "segmentation", "allele_bank", "barcode_reference", "output"],
        "path",
    ),
    "cutadapt": {
        "threads": "positive integer",
        "primer_length": "positive integer",
        "quality_cutoff": "Phred score (0-93)",
        "min_read_length": "positive integer",
        "error_rate": "fraction in [0, 1]",
    },
    "spatial_barcode": {"threads": "positive integer", "barcode_type": "V2"},
    "barcode_qc": {
        "min_reads_per_molecule": "positive integer",
        "error_rate": "fraction in [0, 1]",
        "min_dominant_fraction": "fraction in [0, 1]",
        "min_reads_per_umi_ratio": "nonnegative number",
        "min_reads_per_corrected_molecule": "positive integer",
    },
    "allele": {"min_sequence_length": "positive integer"},
    "matrix": {"cellbin": "true or false"},
    "clone_qc": {"allele_frequency_cutoff": "fraction in [0, 1]"},
    "integration": {
        "max_sample_count": "nonnegative integer",
        "allele_count_cutoff": "positive integer",
        "iterations": "positive integer",
    },
    "spatial": {
        "um_per_pixel": "positive number",
        "sample_um_per_pixel": "sample to positive scale mapping",
        "hires_max_size": "positive integer or null",
        "lowres_max_size": "positive integer or null",
        "marker_diameter_px": "positive number",
    },
    "output": {
        "export_anndata": "true or false",
        "keep_intermediate": "true or false",
        "save_figures": "true or false",
        "figure_format": "figure format",
    },
}


STAGE_INPUTS = {
    "preprocess": [
        "paths.fastq",
        "paths.barcode_reference",
        "cutadapt",
        "spatial_barcode",
    ],
    "barcode-qc": ["barcode_qc", "allele", "output.save_figures"],
    "matrix": [
        "paths.images",
        "paths.barcode_reference",
        "spatial_barcode.barcode_type",
    ],
    "clone-qc": ["paths.allele_bank", "clone_qc"],
    "integrate": ["integration", "clone_qc", "output.save_figures"],
    "export": ["paths.images", "paths.rna", "paths.segmentation", "spatial"],
}


def _required(config, stage, locus):
    required = {"matrix.cellbin", "paths.output"}
    stages = stages_for(config, stage, locus)
    if stage in ("check", "run"):
        required.add("output.keep_intermediate")
        if "integrate" in stages:
            required.add("output.export_anndata")
    for name in stages:
        required.update(STAGE_INPUTS[name])
    if "matrix" in stages and config["matrix"]["cellbin"]:
        required.add("paths.segmentation")
    if "output.save_figures" in required and config.get("output", {}).get("save_figures"):
        required.add("output.figure_format")
    return required


def validate_settings(config, stage, locus):
    if not isinstance(config, dict):
        raise TypeError("Expected a YAML mapping of analysis settings.")
    errors = []
    for key in ("samples", "loci"):
        items = config.get(key)
        if not isinstance(items, list) or not items or not all(map(_text, items)):
            errors.append(f"{key} must be a nonempty list of names")
        elif len(set(items)) != len(items):
            errors.append(f"Duplicate names in {key}")
        elif key == "loci" and not set(items).issubset(LOCUS_NAMES):
            errors.append("Choose loci from CA, RA and TA")
        elif any(Path(v).name != v or v in (".", "..") for v in items):
            errors.append(f"Invalid name in {key}")
    for section in config.keys() - SECTIONS.keys() - {"samples", "loci"}:
        errors.append(f"Unknown section {section}")
    for section, fields in SECTIONS.items():
        values = config.get(section, {})
        if not isinstance(values, dict):
            errors.append(f"{section} must be a mapping")
            continue
        for key, value in values.items():
            rule = fields.get(key)
            if not rule:
                errors.append(f"Unknown parameter {section}.{key}")
            elif not RULES[rule](value):
                errors.append(f"{section}.{key} must be {rule}, got {value!r}")
    if isinstance(config.get("matrix", {}), dict) and "cellbin" not in config.get("matrix", {}):
        errors.append("Missing matrix.cellbin")
    if not errors:
        required = _required(config, stage, locus)
        for section, fields in SECTIONS.items():
            for key in fields:
                name = f"{section}.{key}"
                if (
                    (name in required or section in required)
                    and key != "sample_um_per_pixel"
                    and key not in config.get(section, {})
                ):
                    errors.append(f"Missing {name}")
    if errors:
        raise ValueError("Invalid configuration\n  - " + "\n  - ".join(sorted(errors)))

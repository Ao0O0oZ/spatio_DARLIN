"""Shared analysis settings and sample paths."""

from pathlib import Path

import yaml

LOCUS_NAMES = {"CA": "Col1a1", "RA": "Rosa", "TA": "Tigre"}


def load_config(filename="config.yaml"):
    """Resolve paths once so commands and notebooks can run from any directory."""
    path = Path(filename).resolve()
    config = yaml.safe_load(path.read_text())
    config["paths"] = {
        name: (path.parent / value).resolve() for name, value in config["paths"].items()
    }
    if not config["loci"] or not set(config["loci"]).issubset(LOCUS_NAMES):
        raise ValueError("Choose loci from CA, RA and TA.")
    for sample in config["samples"]:
        if not sample or sample in (".", "..") or Path(sample).name != sample:
            raise ValueError(f"Expected a sample name, got {sample!r}.")
    return config


def sample_dir(config, sample):
    return config["paths"]["output"] / sample


def save_config(config, sample):
    """Save a runnable copy with absolute paths, independent of its new location."""
    root = sample_dir(config, sample)
    root.mkdir(parents=True, exist_ok=True)
    paths = {key: str(path) for key, path in config["paths"].items()}
    (root / "config.yaml").write_text(yaml.safe_dump({**config, "paths": paths}, sort_keys=False))


def work_dir(config, sample, locus):
    return sample_dir(config, sample) / "intermediate" / locus


def log_path(config, sample, locus, stage):
    logs = sample_dir(config, sample) / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    return logs / f"{locus}_{stage}.log"

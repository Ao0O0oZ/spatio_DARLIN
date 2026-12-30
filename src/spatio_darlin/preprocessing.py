"""Trim both primers from read 2 while preserving read pairs."""

import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from darlin_core.config.amplicon_configs import load_carlin_config_by_locus

from .config import LOCUS_NAMES, log_path, work_dir


def primer_ends(locus, length):
    sequence = load_carlin_config_by_locus(locus=LOCUS_NAMES[locus]).sequence
    return sequence.primer5[-length:], (sequence.secondary_sequence + sequence.primer3)[:length]


def fastq_pair(directory, sample, locus):
    for suffix in ("fastq.gz", "fq.gz"):
        pair = [directory / f"{sample}_{locus}_R{mate}.{suffix}" for mate in (1, 2)]
        if all(path.is_file() for path in pair):
            return pair
    raise FileNotFoundError(f"Missing FASTQ pair for {sample}_{locus} in {directory}")


def trim_primers(config, sample, locus):
    """Require both ends to match in successive Cutadapt passes."""
    params = config["cutadapt"]
    primer5, primer3 = primer_ends(locus, params["primer_length"])
    inputs = fastq_pair(config["paths"]["fastq"], sample, locus)
    directory = work_dir(config, sample, locus) / "cutadapt"
    directory.mkdir(parents=True, exist_ok=True)
    outputs = [directory / f"R{mate}.fastq.gz" for mate in (1, 2)]
    options = [
        "cutadapt",
        "-j",
        str(params["threads"]),
        "-q",
        str(params["quality_cutoff"]),
        "-m",
        str(params["min_read_length"]),
        "--error-rate",
        str(params["error_rate"]),
        "--discard-untrimmed",
    ]
    with (
        TemporaryDirectory(dir=directory) as tmp,
        log_path(config, sample, locus, "cutadapt").open("w") as log,
    ):
        first_pass = [Path(tmp) / path.name for path in outputs]
        for flag, primer, source, target in [
            ("-A", primer3, inputs, first_pass),
            ("-G", primer5, first_pass, outputs),
        ]:
            cmd = [
                *options,
                flag,
                primer,
                "--overlap",
                str(len(primer)),
                "-o",
                target[0],
                "-p",
                target[1],
                *source,
            ]
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    return outputs

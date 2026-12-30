"""Export spatial matrices and aggregate level 1 spots with a fixed cell map."""

import shutil
import subprocess
import sys

from .bstmatrix import run_bstmatrix
from .config import log_path, sample_dir


def aggregate_cells(config, sample, locus, level_one, target):
    segmentation = config["paths"]["segmentation"] / sample
    script = config["paths"]["bstmatrix"] / "cell_split/get_mtx.py"
    cmd = [
        sys.executable,
        script,
        "-i",
        level_one,
        "-c",
        segmentation / "all_barcode_num.txt",
        "-o",
        target,
    ]
    with log_path(config, sample, locus, "cellbin").open("w") as log:
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    shutil.copy2(segmentation / "barcodes_pos.tsv.gz", target)


def generate_matrices(config, sample, locus):
    """Retain the full-slide matrices used by the reference notebooks."""
    output = run_bstmatrix(config, sample, locus, "3,4,5")
    return export_matrices(config, sample, locus, output)


def export_matrices(config, sample, locus, output):
    """Collect complete spatial levels and aggregate the original level 1 matrix."""
    levels = output / "05.AllheStat/level_matrix"
    destination = sample_dir(config, sample) / "matrices" / locus
    destination.mkdir(parents=True, exist_ok=True)
    for level in config["matrix"]["levels"]:
        name = f"level_{level}"
        shutil.copytree(levels / name, destination / name, dirs_exist_ok=True)
    if config["matrix"]["cellbin"]:
        aggregate_cells(config, sample, locus, levels / "level_1", destination / "cellbin")
    return destination

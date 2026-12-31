"""Sequential analysis stages shared by the command line and notebooks."""

import pandas as pd

from . import native
from .allele import annotate_alleles
from .barcode_qc import (
    barcode_fractions,
    correct_barcodes,
    filter_carryover,
    filter_molecules,
    summarize_spots,
    write_molecules,
)
from .config import log_path, sample_dir, work_dir
from .matrix import generate_matrices
from .preprocessing import trim_primers

__all__ = ["generate_matrices", "integrate_loci", "preprocess", "run_barcode_qc", "run_clone_qc"]


def preprocess(config, sample, locus):
    native.check_read_references(config)
    trim_primers(config, sample, locus)
    # Former entry point: run_bstmatrix(config, sample, locus, "1")
    return native.extract(config, sample, locus)


def save_metrics(root, filename, locus, rows):
    """Replace only the current locus when rerunning part of a sample."""
    path = root / "qc" / filename
    path.parent.mkdir(parents=True, exist_ok=True)
    table = pd.DataFrame(rows)
    table.insert(0, "locus", locus)
    if path.exists():
        previous = pd.read_csv(path, sep="\t")
        table = pd.concat([previous[previous.locus != locus], table])
    table = table.convert_dtypes()
    table.sort_values("locus", kind="stable").to_csv(path, sep="\t", index=False)


def calculate_barcode_qc(raw, params):
    """Keep the successive molecule tables so each filter can be inspected."""
    supported = filter_molecules(raw, params["min_reads_per_molecule"])
    corrected = barcode_fractions(correct_barcodes(supported, params["error_rate"]))
    dominant = corrected[corrected["fraction"] >= params["min_dominant_fraction"]]
    spots = summarize_spots(dominant)
    filtered = filter_carryover(
        dominant,
        spots,
        params["min_reads_per_umi_ratio"],
        params["min_reads_per_corrected_molecule"],
    )
    stages = {
        "spatial": raw,
        "supported": supported,
        "corrected": corrected,
        "dominant": dominant,
        "filtered": filtered,
    }
    return stages, spots


def write_barcode_results(config, sample, locus, lengths, stages):
    """Write molecule counts, allele calls and the QC summary for one locus."""
    root = sample_dir(config, sample)
    directory = work_dir(config, sample, locus) / "molecules"
    write_molecules(stages["filtered"], directory)
    calls = annotate_alleles(directory, locus, **config["allele"])
    destination = root / "matrices" / locus
    destination.mkdir(parents=True, exist_ok=True)
    calls.to_csv(destination / "alleles.tsv", sep="\t", index=False)

    metrics = [{"stage": "trimmed", "reads": lengths.sum()}]
    for stage, table in stages.items():
        metrics.append(
            {
                "stage": stage,
                "reads": table.reads.sum(),
                "molecules": len(table),
                "spots": table.spot.nunique(),
                "barcodes": table.barcode.nunique(),
            }
        )
    save_metrics(root, "barcode_qc.tsv", locus, metrics)
    lengths.to_csv(root / "qc" / f"{locus}_read_lengths.tsv", sep="\t")
    pd.DataFrame(metrics).to_string(log_path(config, sample, locus, "barcode_qc"), index=False)


def run_barcode_qc(config, sample, locus):
    """Correct barcodes, collect diagnostics and annotate the retained sequences."""
    work = work_dir(config, sample, locus)
    raw, lengths = native.load_molecules(work)
    stages, spots = calculate_barcode_qc(raw, config["barcode_qc"])
    write_barcode_results(config, sample, locus, lengths, stages)
    if config["output"]["save_figures"]:
        from .plotting import plot_barcode_qc

        plot_barcode_qc(config, sample, locus, lengths, stages["corrected"], spots)
    return stages["filtered"]


def run_clone_qc(config, sample, locus):
    """Save all annotated entries and a separate table of retained alleles."""
    from .clone_qc import classify_alleles, clone_metrics, load_cell_alleles, summarize_alleles

    root = sample_dir(config, sample)
    counts, total = load_cell_alleles(root / "matrices" / locus, sample, locus)
    bank = pd.read_csv(config["paths"]["allele_bank"] / f"allele_bank_Gr_{locus}.csv.gz")
    cells = classify_alleles(counts, bank, **config["clone_qc"])
    passing = cells[cells.is_dominant & cells.is_edited & cells.is_rare]
    alleles = summarize_alleles(passing)
    directory = root / "clones" / locus
    directory.mkdir(parents=True, exist_ok=True)
    cells.to_csv(directory / "cells.tsv", sep="\t", index=False)
    alleles.to_csv(directory / "alleles.tsv", sep="\t", index=False)
    save_metrics(root, "clone_qc.tsv", locus, clone_metrics(cells, total))
    return cells, alleles


def integrate_loci(config, sample):
    """Combine retained alleles and save cell, clone and cell–allele tables."""
    from .integration import integrate_alleles, joint_tables, locus_overlap
    from .plotting import plot_overlap

    root = sample_dir(config, sample)
    directory = root / "clones"
    loci = config["loci"]
    by_locus = []
    tables = {}
    for locus in loci:
        alleles = pd.read_csv(directory / locus / "alleles.tsv", sep="\t", dtype={"CB": str})
        by_locus.append(alleles.assign(locus=locus))
        if config["output"]["save_figures"]:
            tables[locus] = pd.read_csv(
                directory / locus / "cells.tsv", sep="\t", dtype={"cell_bc": str}
            )
    combined = pd.concat(by_locus, ignore_index=True)
    if config["output"]["save_figures"]:
        before, after = locus_overlap(tables, config["integration"]["max_sample_count"])
        plot_overlap(config, sample, before, after)

    assignments = integrate_alleles(
        combined, loci, config["clone_qc"]["allele_frequency_cutoff"], **config["integration"]
    )
    cells, clones = joint_tables(assignments, sample)
    joint = directory / "joint"
    joint.mkdir(exist_ok=True)
    assignments.to_csv(joint / "alleles.tsv", sep="\t", index=False)
    cells.to_csv(joint / "cells.tsv", sep="\t", index=False)
    clones.to_csv(joint / "clones.tsv", sep="\t", index=False)
    summary = {
        "sample": sample,
        "cell_allele_records": len(assignments),
        "assigned_cells": len(cells),
        "joint_clones": len(clones),
    }
    pd.DataFrame([summary]).to_csv(root / "summary.tsv", sep="\t", index=False)
    return cells, clones

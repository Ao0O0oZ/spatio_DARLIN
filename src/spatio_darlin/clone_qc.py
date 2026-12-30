"""Identify dominant, edited and rare alleles in cell-level matrices."""

import pandas as pd
from scipy.io import mmread


def load_cell_alleles(directory, sample, locus):
    """Return annotated nonzero entries and the cell count before annotation."""
    cellbin = directory / "cellbin"
    matrix = mmread(cellbin / "matrix.mtx.gz").tocoo()
    features = pd.read_csv(cellbin / "features.tsv.gz", sep="\t", header=None)
    cells = pd.read_csv(cellbin / "barcodes.tsv.gz", sep="\t", header=None, dtype=str)
    counts = pd.DataFrame(
        {
            "cell_bc": cells[0].to_numpy()[matrix.col],
            "barcode": features[0].to_numpy()[matrix.row],
            "n_umi": matrix.data,
        }
    )
    annotations = pd.read_csv(directory / "alleles.tsv", sep="\t")
    annotations = annotations.dropna(subset=["allele"]).drop_duplicates("barcode")
    table = counts.merge(annotations, on="barcode", validate="many_to_one")
    table["cell_id"] = sample + "_" + table["cell_bc"]
    table["sample"] = sample
    table["locus"] = locus
    return table, counts["cell_bc"].nunique()


def classify_alleles(table, bank, allele_frequency_cutoff):
    """Mark a unique UMI leader per cell. A tie leaves no dominant barcode."""
    fields = ["normalized_count", "sample_count"]
    table = table.merge(bank[["allele", *fields]], how="left", on="allele", validate="many_to_one")
    # Unobserved alleles have zero occurrences in the reference bank.
    table[fields] = table[fields].fillna(0)
    table["cell_umi"] = table.groupby("cell_id")["n_umi"].transform("sum")
    table["fraction"] = table["n_umi"] / table["cell_umi"]
    table = table.sort_values(["cell_id", "n_umi"], ascending=[True, False], kind="stable")
    # Two joint leaders both receive rank 1.5, so neither passes.
    rank = table.groupby("cell_id")["fraction"].rank(method="average", ascending=False)
    table["is_dominant"] = rank == 1
    table["is_edited"] = table["allele"].ne("[]")
    table["is_rare"] = table["normalized_count"] < allele_frequency_cutoff
    return table.reset_index(drop=True)


def summarize_alleles(passing):
    """Format per-allele counts and cell lists for MosaicLineage."""
    alleles = passing.groupby("allele", as_index=False, sort=True).agg(
        UMI_count=("n_umi", "sum"),
        sample=("sample", "first"),
        CB=("cell_bc", ",".join),
        CB_N=("cell_bc", "size"),
        normalized_count=("normalized_count", "first"),
        sample_count=("sample_count", "first"),
    )
    alleles.insert(3, "mouse", alleles["sample"].str.split("_").str[0])
    return alleles.sort_values("allele", ascending=False).reset_index(drop=True)


def clone_metrics(table, total_cells):
    """Report cumulative filters with the original nonzero cell count as denominator."""
    metrics = [{"stage": "detected", "cells": total_cells}]
    for stage in ("annotated", "dominant", "edited", "rare"):
        if stage != "annotated":
            table = table[table[f"is_{stage}"]]
        metrics.append(
            {"stage": stage, "cells": table.cell_id.nunique(), "alleles": table.allele.nunique()}
        )
    return metrics

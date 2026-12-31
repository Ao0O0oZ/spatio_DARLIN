"""Count and correct lineage barcodes within each spatial barcode and UMI."""

from math import ceil

import pandas as pd
from umi_tools import UMIClusterer


def filter_molecules(molecules, min_reads):
    """Apply read support to each distinct raw sequence before clustering."""
    return molecules.loc[molecules["reads"] >= min_reads].copy()


def correct_barcodes(molecules, error_rate):
    """Cluster equally long sequences using the directional UMI-tools algorithm."""
    molecules = molecules[["spot", "umi", "barcode", "reads"]]
    cluster = UMIClusterer(cluster_method="directional")
    molecules = molecules.assign(length=molecules["barcode"].str.len())
    molecules = molecules.sort_values(["spot", "umi", "barcode"])

    # Most groups have only one sequence and need no clustering.
    keys = ["spot", "umi", "length"]
    multiple = molecules.duplicated(keys, keep=False)
    if not multiple.any():
        return molecules.reset_index(drop=True)
    singletons = molecules.loc[~multiple]
    rows = []
    for (spot, umi, length), group in molecules[multiple].groupby(keys, sort=False):
        counts = dict(zip(group["barcode"].str.encode("ascii"), group["reads"]))
        threshold = max(1, ceil(length * error_rate))
        for members in cluster(counts, threshold=threshold):
            representative = max(members, key=counts.get)
            reads = sum(counts[member] for member in members)
            rows.append((spot, umi, representative.decode(), reads, length))

    corrected = pd.DataFrame(rows, columns=molecules.columns)
    combined = pd.concat([singletons, corrected], ignore_index=True)
    return combined.sort_values(["spot", "umi", "barcode"]).reset_index(drop=True)


def barcode_fractions(molecules):
    """Compute read shares across all barcode lengths within a spot and UMI."""
    total = molecules.groupby(["spot", "umi"])["reads"].transform("sum")
    return molecules.assign(fraction=molecules["reads"] / total)


def summarize_spots(molecules):
    spots = molecules.groupby("spot").agg(reads=("reads", "sum"), umis=("umi", "nunique"))
    spots["reads_per_umi"] = spots["reads"] / spots["umis"]
    return spots


def filter_carryover(molecules, spots, min_ratio, min_reads):
    """Apply the spot ratio and the corrected molecule read threshold separately."""
    valid_spots = spots.index[spots["reads_per_umi"] >= min_ratio]
    keep = molecules["spot"].isin(valid_spots) & (molecules["reads"] >= min_reads)
    return molecules.loc[keep].copy()


def write_molecules(molecules, directory):
    """Write filtered molecules and ordered lineage features for matrix construction."""
    directory.mkdir(parents=True, exist_ok=True)
    molecules[["spot", "umi", "barcode", "reads"]].to_csv(
        directory / "out.umi_gene.tsv", sep="\t", index=False, header=False
    )
    sequences = molecules["barcode"].drop_duplicates()
    features = pd.DataFrame({"id": sequences, "name": sequences, "type": "Lineage Barcode"})
    features.to_csv(directory / "features.tsv", sep="\t", index=False, header=False)

"""Count and correct lineage barcodes within each spatial barcode and UMI."""

from collections import Counter
from math import ceil

import dnaio
import numpy as np
import pandas as pd
from umi_tools import UMIClusterer


def count_molecules(fastq, spatial_dir):
    """Join read 2 sequences to the zero-based read indices reported by BSTMatrix."""
    with (spatial_dir / "out.qual.stat").open() as handle:
        total = int(next(handle).split("\t")[1])

    # Each line represents one corrected spot and UMI. A compact lookup keeps
    # FASTQ order independent of the order in which BSTMatrix writes its groups.
    group_index = np.full(total, -1, dtype=np.int32)
    groups = []
    with (spatial_dir / "out.bc_umi_read.tsv.id").open() as handle:
        for index, line in enumerate(handle):
            spot, umi, indices = line.split("\t", 2)
            groups.append((spot, umi))
            group_index[np.fromstring(indices, sep="\t", dtype=np.int64)] = index

    counts = [Counter() for _ in groups]
    lengths = Counter()
    with dnaio.open(fastq) as records:
        for record, index in zip(records, group_index, strict=True):
            sequence = record.sequence
            lengths[len(sequence)] += 1
            if index >= 0:
                counts[index][sequence] += 1

    rows = (
        (spot, umi, sequence, reads)
        for (spot, umi), counter in zip(groups, counts)
        for sequence, reads in counter.items()
    )
    molecules = pd.DataFrame(rows, columns=["spot", "umi", "barcode", "reads"])
    return molecules, pd.Series(lengths, name="reads").sort_index().rename_axis("length")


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
    """Write the two headerless files expected by BSTMatrix step 3."""
    directory.mkdir(parents=True, exist_ok=True)
    molecules[["spot", "umi", "barcode", "reads"]].to_csv(
        directory / "out.umi_gene.tsv", sep="\t", index=False, header=False
    )
    sequences = molecules["barcode"].drop_duplicates()
    features = pd.DataFrame({"id": sequences, "name": sequences, "type": "Lineage Barcode"})
    features.to_csv(directory / "features.tsv", sep="\t", index=False, header=False)

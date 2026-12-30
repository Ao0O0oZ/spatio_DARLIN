"""Annotate corrected sequences against the locus-specific DARLIN reference."""

import pandas as pd
from darlin_core import analyze_sequences

from .config import LOCUS_NAMES


def annotate_alleles(directory, locus, min_sequence_length):
    features = pd.read_csv(directory / "features.tsv", sep="\t", header=None)
    annotations = analyze_sequences(
        sequences=features[0].tolist(),
        config=LOCUS_NAMES[locus],
        min_sequence_length=min_sequence_length,
        verbose=False,
    ).to_df()
    annotations.to_csv(directory / "features_annotation.tsv", sep="\t", index=False)
    table = features[[0]].rename(columns={0: "barcode"})
    calls = annotations[["query", "mutations"]].rename(
        columns={"query": "barcode", "mutations": "allele"}
    )
    return table.merge(calls, on="barcode", how="left")

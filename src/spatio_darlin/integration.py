"""Assign joint clones to cells using the retained alleles from each locus."""

import pandas as pd


def integrate_alleles(
    alleles, loci, frequency_cutoff, max_sample_count, allele_count_cutoff, iterations
):
    from mosaiclineage import DARLIN

    cells = DARLIN.generate_sc_CARLIN_from_CARLIN_output(alleles.copy())
    remaining = cells[
        (cells["normalized_count"] < frequency_cutoff) & (cells["sample_count"] <= max_sample_count)
    ]
    accepted = []
    for _ in range(iterations):
        if remaining.empty:
            break
        # MosaicLineage pivots by locus and expects a column for every requested locus.
        observed = [locus for locus in loci if locus in remaining["locus"].values]
        _, assignments, _ = DARLIN.assign_clone_id_by_integrating_locus(
            remaining,
            sample_count_cutoff=max_sample_count + 1,
            joint_allele_N_cutoff=allele_count_cutoff,
            locus_list=observed,
            prob_cutoff=frequency_cutoff,
        )
        keep = assignments["joint_allele_num"] < allele_count_cutoff
        accepted.append(assignments[keep])
        remaining = assignments[~keep]

    if not accepted:
        return remaining.reindex(columns=[*remaining.columns, "joint_clone_id", "joint_allele_num"])
    return pd.concat(accepted, ignore_index=True)


def joint_tables(assignments, sample):
    """Count distinct cells, even when several loci support the same assignment."""
    cells = assignments[["cell_bc", "joint_clone_id", "joint_allele_num"]].drop_duplicates().copy()
    cells.insert(0, "cell_id", sample + "_" + cells["cell_bc"])
    clones = cells.groupby("joint_clone_id", as_index=False).agg(
        n_cells=("cell_id", "nunique"), n_alleles=("joint_allele_num", "first")
    )
    return cells.sort_values("cell_id"), clones.sort_values(
        "n_cells", ascending=False, kind="stable"
    )


def locus_overlap(tables, max_sample_count):
    """Compare dominant calls before and after selecting cells across loci."""
    dominant = {locus: df[df.is_dominant] for locus, df in tables.items()}
    passing = set()
    for df in dominant.values():
        keep = df.is_edited & df.is_rare & (df.sample_count <= max_sample_count)
        passing.update(df.loc[keep, "cell_bc"])
    before = {locus: set(df.cell_bc) for locus, df in dominant.items()}
    after = {locus: cells & passing for locus, cells in before.items()}
    return before, after

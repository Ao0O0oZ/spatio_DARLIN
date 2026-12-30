"""Diagnostic plots for barcode filtering and locus overlap."""

import matplotlib.patheffects as effects
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm

from .config import sample_dir

COLORS = {"CA": "#8ac926", "RA": "#ffca3a", "TA": "#ff595e"}


def save_figure(fig, config, sample, name):
    directory = sample_dir(config, sample) / "qc/figures"
    directory.mkdir(parents=True, exist_ok=True)
    fig.savefig(directory / f"{name}.{config['output']['figure_format']}", bbox_inches="tight")
    plt.close(fig)


def plot_read_lengths(lengths):
    """Reconstruct the original 100-bin density plots from counts at each length."""
    fig, axes = plt.subplots(
        len(lengths), 1, figsize=(6, 1.45 * len(lengths) + 0.5), sharex=True, layout="constrained"
    )
    for ax, (locus, counts) in zip(np.atleast_1d(axes), lengths.items()):
        ax.hist(
            counts.index,
            weights=counts,
            bins=100,
            density=True,
            color=COLORS[locus],
            alpha=0.8,
            label=locus,
        )
        ax.set_ylabel("Density")
        ax.legend(loc="upper right", frameon=False)
        ax.minorticks_on()
        ax.tick_params(which="major", direction="out", length=3, width=1)
        ax.tick_params(which="minor", direction="out", length=2, width=0.5)
    fig.axes[-1].set_xlabel("Trimmed R2 length (bp)")
    return fig


def plot_barcode_fractions(locus, fractions, minimum):
    """Inspect all corrected candidates before selecting a dominant barcode."""
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.2), layout="constrained")
    fig.suptitle(f"{locus}   |   Barcode dominance")
    axes[0].hist(fractions.fraction, bins=50, color=COLORS[locus], edgecolor="white")
    axes[0].set_ylabel("Corrected barcode candidates")
    axes[0].ticklabel_format(axis="y", style="sci", scilimits=(0, 0), useMathText=True)
    axes[1].scatter(
        fractions.fraction, fractions.reads, s=0.1, color=COLORS[locus], alpha=0.04, rasterized=True
    )
    axes[1].set(ylabel="Reads", yscale="log")
    for ax in axes:
        ax.axvline(minimum, color="#404040", ls="--", lw=0.8)
        ax.set_xlabel("Read fraction within a spot and UMI")
    return fig


def plot_carryover(locus, spots, minimum):
    """Compare the spot-level read and UMI counts with the retention curve."""
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.4), width_ratios=[1, 1.6], layout="constrained")
    fig.suptitle(f"{locus}   |   Capture-oligo carryover")
    points = axes[0].scatter(
        spots.reads,
        spots.umis,
        c=spots.reads_per_umi,
        cmap="RdYlBu_r",
        norm=LogNorm(vmin=1, vmax=100, clip=True),
        s=2,
        rasterized=True,
    )
    diagonal = [spots.umis.min(), spots.umis.max()]
    axes[0].plot(diagonal, diagonal, color="#404040", ls="--", lw=1)
    axes[0].set(xscale="log", yscale="log", xlabel="Reads", ylabel="UMIs")
    fig.colorbar(points, ax=axes[0], label="k (reads / UMI)")
    # The insertion index counts values strictly below each candidate cutoff.
    cutoffs = np.arange(1, max(30, minimum + 2))
    values = np.sort(spots.reads_per_umi)
    retained = len(values) - np.searchsorted(values, cutoffs)
    axes[1].plot(cutoffs, retained, marker="o", ms=4, color=COLORS[locus], alpha=0.8)
    axes[1].axvline(minimum, color="#404040", ls="--", lw=0.8)
    axes[1].set(xlabel="k cutoff (reads / UMI)", ylabel="Spots at or above cutoff")
    axes[1].ticklabel_format(axis="y", style="sci", scilimits=(0, 0), useMathText=True)
    axes[1].grid(True, ls="--", alpha=0.4)
    return fig


def plot_barcode_qc(config, sample, locus, lengths, fractions, spots):
    params = config["barcode_qc"]
    save_figure(plot_read_lengths({locus: lengths}), config, sample, f"{locus}_read_length")
    fraction_plot = plot_barcode_fractions(locus, fractions, params["min_dominant_fraction"])
    save_figure(fraction_plot, config, sample, f"{locus}_barcode_fraction")
    carryover = plot_carryover(locus, spots, params["min_reads_per_umi_ratio"])
    save_figure(carryover, config, sample, f"{locus}_reads_per_umi")

    # A single-locus rerun can refresh the comparison using the other saved counts.
    qc = sample_dir(config, sample) / "qc"
    paths = {name: qc / f"{name}_read_lengths.tsv" for name in config["loci"]}
    if len(paths) > 1 and all(path.exists() for path in paths.values()):
        counts = {
            name: pd.read_csv(path, sep="\t", index_col="length")["reads"]
            for name, path in paths.items()
        }
        save_figure(plot_read_lengths(counts), config, sample, "read_length")


def draw_locus_overlap(ax, groups):
    """Label the intersections and outline each locus with its own color."""
    from matplotlib_venn import venn2, venn3

    draw = venn3 if len(groups) == 3 else venn2
    diagram = draw(list(groups.values()), set_labels=list(groups), alpha=0, ax=ax)
    for locus, center, radius in zip(groups, diagram.centers, diagram.radii):
        circle = plt.Circle((center.x, center.y), radius, fill=False, color=COLORS[locus], lw=1.8)
        ax.add_patch(circle)

    # Small intersections can place counts directly on a circle boundary.
    for label in diagram.subset_labels:
        if label is not None:
            label.set_path_effects([effects.withStroke(linewidth=2, foreground="white")])


def plot_overlap(config, sample, before, after):
    if len(before) < 2:
        return
    for label, groups in [("before", before), ("after", after)]:
        fig, ax = plt.subplots(figsize=(5, 4))
        draw_locus_overlap(ax, groups)
        total = len(set.union(*groups.values()))
        ax.set_title(f"Dominant calls {label} cell filtering\n{total:,} cells")
        save_figure(fig, config, sample, f"locus_overlap_{label}_filtering")

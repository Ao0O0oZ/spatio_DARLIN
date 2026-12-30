"""Check that the diagnostic plots use the observations before each filter."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import to_hex

from spatio_darlin.plotting import (
    COLORS,
    draw_locus_overlap,
    plot_barcode_fractions,
    plot_carryover,
    plot_read_lengths,
)


def test_read_density_matches_uncompressed_lengths():
    lengths = {
        "CA": pd.Series([2, 1], index=[11, 18]),
        "RA": pd.Series([1, 3], index=[12, 16]),
        "TA": pd.Series([4, 2], index=[14, 19]),
    }
    fig = plot_read_lengths(lengths)
    assert len(fig.axes) == 3
    assert COLORS == {"CA": "#8ac926", "RA": "#ffca3a", "TA": "#ff595e"}
    for ax, (locus, counts) in zip(fig.axes, lengths.items()):
        assert ax.get_legend().texts[0].get_text() == locus
        assert to_hex(ax.patches[0].get_facecolor()) == COLORS[locus]
        observations = np.repeat(counts.index, counts)
        expected, _ = np.histogram(observations, bins=100, density=True)
        np.testing.assert_allclose([bar.get_height() for bar in ax.patches], expected)
    plt.close(fig)


def test_barcode_and_spot_thresholds():
    candidates = pd.DataFrame({"fraction": [0.2, 0.8, 1.0], "reads": [2, 8, 12]})
    fig = plot_barcode_fractions("RA", candidates, 0.8)
    histogram, scatter = fig.axes
    assert sum(bar.get_height() for bar in histogram.patches) == 3
    assert to_hex(histogram.patches[0].get_facecolor()) == COLORS["RA"]
    assert to_hex(scatter.collections[0].get_facecolor()[0]) == COLORS["RA"]
    assert scatter.get_yscale() == "log"
    for ax in fig.axes:
        np.testing.assert_allclose(ax.lines[0].get_xdata(), [0.8, 0.8])
    plt.close(fig)

    spots = pd.DataFrame({"reads": [4, 20, 22], "umis": [2, 2, 2], "reads_per_umi": [2, 10, 11]})
    fig = plot_carryover("TA", spots, 10)
    scatter, retention = fig.axes[:2]
    assert scatter.get_xscale() == scatter.get_yscale() == "log"
    assert scatter.collections[0].get_cmap().name == "RdYlBu_r"
    assert retention.lines[0].get_color() == COLORS["TA"]
    cutoffs, retained = retention.lines[0].get_data()
    np.testing.assert_array_equal(cutoffs, np.arange(1, 30))
    np.testing.assert_array_equal(retained, [(spots.reads_per_umi >= k).sum() for k in cutoffs])
    plt.close(fig)


@pytest.mark.parametrize("loci", [("RA", "CA"), ("CA", "RA", "TA")])
def test_locus_outlines_and_labels(loci):
    groups = {locus: {locus, "shared"} for locus in loci}
    fig, ax = plt.subplots()
    draw_locus_overlap(ax, groups)
    circles = [patch for patch in ax.patches if isinstance(patch, plt.Circle)]
    assert [to_hex(circle.get_edgecolor()) for circle in circles] == [
        COLORS[locus] for locus in loci
    ]
    assert all(patch.get_facecolor()[3] == 0 for patch in ax.patches)
    labels = {text.get_text() for text in ax.texts}
    assert labels.issuperset([*loci, "1"])
    plt.close(fig)

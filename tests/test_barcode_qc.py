from pathlib import Path

import pandas as pd

from spatio_darlin.barcode_qc import (
    barcode_fractions,
    correct_barcodes,
    filter_carryover,
    filter_molecules,
    summarize_spots,
    write_molecules,
)
from spatio_darlin.config import load_config


def test_correction_respects_spot_umi_and_length(tmp_path):
    raw = pd.DataFrame(
        [
            ("s", "u", "AAAA", 14),
            ("s", "u", "AAAT", 2),
            ("s", "u", "AAA", 4),
            ("s", "u", "TTTT", 1),
            ("s", "v", "AAAT", 3),
            ("t", "u", "AAAT", 3),
        ],
        columns=["spot", "umi", "barcode", "reads"],
    )
    corrected = correct_barcodes(filter_molecules(raw, 2), 0.02)
    assert len(corrected) == 4
    assert corrected.reads.sum() == 26
    fractions = barcode_fractions(corrected)
    dominant = fractions[fractions.fraction >= 0.8]
    spots = summarize_spots(dominant)
    assert spots.loc["s", "reads_per_umi"] == 9.5
    filtered = filter_carryover(dominant, spots, min_ratio=9.5, min_reads=16)
    write_molecules(filtered, tmp_path)
    assert (tmp_path / "out.umi_gene.tsv").read_text() == "s\tu\tAAAA\t16\n"
    assert (tmp_path / "features.tsv").read_text() == "AAAA\tAAAA\tLineage Barcode\n"


def test_relative_paths_follow_the_config_file(tmp_path, monkeypatch):
    path = tmp_path / "config.yaml"
    path.write_text((Path(__file__).parents[1] / "config.yaml").read_text())
    monkeypatch.chdir(tmp_path.parent)
    assert load_config(path)["paths"]["output"] == tmp_path / "results"

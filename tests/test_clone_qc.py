import pandas as pd

from spatio_darlin.clone_qc import classify_alleles, clone_metrics, summarize_alleles


def test_ties_unedited_calls_and_frequency_boundary():
    counts = pd.DataFrame(
        {
            "cell_id": ["a", "a", "b", "c", "c", "d", "e"],
            "n_umi": [2, 2, 1, 9, 3, 1, 1],
            "allele": ["x", "y", "[]", "x", "z", "y", "x"],
        }
    )
    counts["cell_bc"] = counts.cell_id
    counts["sample"] = "sample"
    bank = pd.DataFrame({"allele": ["y"], "normalized_count": [1e-5], "sample_count": [2]})
    cells = classify_alleles(counts, bank, 1e-5)
    assert cells.loc[cells.is_dominant, "cell_id"].tolist() == ["b", "c", "d", "e"]
    assert not cells.loc[cells.allele == "y", "is_rare"].any()
    assert [row["cells"] for row in clone_metrics(cells, 6)] == [6, 5, 4, 3, 2]
    alleles = summarize_alleles(cells[cells.is_dominant & cells.is_edited & cells.is_rare])
    assert alleles.loc[0, "CB"] == "c,e"
    assert alleles.loc[0, "UMI_count"] == 10
    assert alleles.loc[0, "normalized_count"] == 0

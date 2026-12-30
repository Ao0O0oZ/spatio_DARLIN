import pandas as pd

from spatio_darlin.integration import integrate_alleles, joint_tables, locus_overlap


def test_cell_passes_if_one_locus_is_rare():
    calls = pd.DataFrame(
        {
            "cell_bc": ["a", "b", "c"],
            "is_dominant": [True, True, False],
            "is_edited": [True, True, True],
            "is_rare": [True, True, True],
            "sample_count": [3, 4, 0],
        }
    )
    before, after = locus_overlap({"CA": calls, "RA": calls.assign(is_rare=False)}, 3)
    assert before == {"CA": {"a", "b"}, "RA": {"a", "b"}}
    assert after == {"CA": {"a"}, "RA": {"a"}}


def test_joint_clone_membership_and_size():
    alleles = pd.DataFrame(
        {
            "sample": ["L0927_Brain"] * 3,
            "locus": ["CA", "RA", "TA"],
            "allele": ["x", "y", "z"],
            "CB": ["a,b", "b", "c"],
            "sample_count": [3, 0, 4],
            "normalized_count": [0.0, 0.0, 0.0],
        }
    )
    assignments = integrate_alleles(alleles, ["CA", "RA", "TA"], 1e-5, 3, 4, 1)
    cells, clones = joint_tables(assignments, "L0927_Brain")
    assert len(assignments) == 3
    assert cells.cell_bc.tolist() == ["a", "b"]
    assert clones.n_cells.tolist() == [2]
    assert clones.joint_clone_id.tolist() == ["CA_x@RA_y"]

"""Export spatial matrices and aggregate Level 1 spots with a fixed cell map."""

from . import native


def generate_matrices(config, sample, locus):
    """Write Level 1 counts and optionally aggregate them by cell."""
    # Former entry point: run_bstmatrix(config, sample, locus, "3,4,5")
    return native.generate(config, sample, locus)

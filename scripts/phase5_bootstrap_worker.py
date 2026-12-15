"""Process-pool worker for the Phase 5 independent bootstrap (verification only)."""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from phase5_icph_verifier import case_bootstrap  # noqa: E402


def run_chunk(args):
    """Run one deterministic chunk of case-bootstrap refits; args = (L, R, X, n, seed, beta0)."""
    left, right, x, n_boot, seed, beta0 = args
    return case_bootstrap(left, right, x, n_boot=n_boot, seed=seed, beta0=beta0)

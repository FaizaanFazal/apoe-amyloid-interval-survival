"""Independent semiparametric interval-censored proportional-hazards estimator.

Phase 5 verification code only. It is written separately from the project's R
`icenReg::ic_sp` workflow and is used to check that the frozen primary estimates
are numerically reproducible; it does not replace the prespecified primary model.

Model (Finkelstein 1986): S(t | x) = S0(t) ** exp(x'beta). For an observation known
to fail in (L, R], the likelihood contribution is S(L | x) - S(R | x); a right-censored
observation (R = inf) contributes S(L | x). The baseline cumulative hazard is a
non-decreasing step function with non-negative jumps only at the distinct finite
right endpoints, a superset of the Turnbull innermost-interval right endpoints, so
the nonparametric maximum likelihood estimate is attainable. Regression coefficients
and bound-constrained (>= 0) jumps are maximised jointly with analytic gradients
(L-BFGS-B), so jumps that belong at zero reach the boundary exactly.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize


@dataclass
class ICPHFit:
    beta: np.ndarray
    loglik: float
    jumps: np.ndarray
    support: np.ndarray
    converged: bool
    n_iter: int
    message: str


def _design(left: np.ndarray, right: np.ndarray):
    finite = np.isfinite(right)
    support = np.unique(right[finite])
    # A_i = sum_j lam_j * 1[t_j <= L_i]; B_i = sum_j lam_j * 1[t_j <= R_i]
    a_mat = (support[None, :] <= left[:, None]).astype(float)
    b_mat = (support[None, :] <= np.where(finite, right, np.inf)[:, None]).astype(float)
    return support, a_mat, b_mat, finite


def _negloglik_and_grad(params, x, a_mat, b_mat, finite, p):
    beta = params[:p]
    lam = params[p:]
    w = np.exp(x @ beta)
    a = a_mat @ lam
    b = b_mat @ lam
    s_l = np.exp(-a * w)
    ll = np.empty_like(a)
    d_a = np.empty_like(a)
    d_b = np.zeros_like(a)
    d_eta = np.empty_like(a)
    # right-censored: log S(L)
    c = ~finite
    ll[c] = -a[c] * w[c]
    d_a[c] = -w[c]
    d_eta[c] = -a[c] * w[c]
    # interval events: log(S(L) - S(R))
    e = finite
    s_r = np.exp(-b[e] * w[e])
    diff = np.maximum(s_l[e] - s_r, 1e-300)
    ll[e] = np.log(diff)
    d_a[e] = -w[e] * s_l[e] / diff
    d_b[e] = w[e] * s_r / diff
    d_eta[e] = (-a[e] * w[e] * s_l[e] + b[e] * w[e] * s_r) / diff
    grad_beta = x.T @ d_eta
    grad_lam = a_mat.T @ d_a + b_mat.T @ d_b
    return -ll.sum(), -np.concatenate([grad_beta, grad_lam])


def fit_icph(left, right, x, beta0=None, tol=1e-10, maxiter=20000) -> ICPHFit:
    """Maximise the semiparametric PH interval-censored likelihood."""
    left = np.asarray(left, float)
    right = np.asarray(right, float)
    x = np.asarray(x, float)
    p = x.shape[1]
    support, a_mat, b_mat, finite = _design(left, right)
    m = support.size
    n_events = finite.sum()
    lam0 = np.full(m, max(n_events, 1) / (len(left) * m))
    start = np.concatenate([np.zeros(p) if beta0 is None else np.asarray(beta0, float), lam0])
    bounds = [(None, None)] * p + [(0.0, None)] * m
    opts = dict(maxiter=maxiter, maxfun=maxiter * 2, ftol=tol, gtol=1e-10, maxcor=50)
    res = minimize(_negloglik_and_grad, start, args=(x, a_mat, b_mat, finite, p), jac=True,
                   method="L-BFGS-B", bounds=bounds, options=opts)
    # restart from the optimum to tighten convergence of boundary (zero) jumps
    res2 = minimize(_negloglik_and_grad, res.x, args=(x, a_mat, b_mat, finite, p), jac=True,
                    method="L-BFGS-B", bounds=bounds, options=opts)
    best = res2 if res2.fun <= res.fun else res
    return ICPHFit(beta=best.x[:p], loglik=-best.fun, jumps=best.x[p:], support=support,
                   converged=bool(best.success) or np.max(np.abs(best.jac[:p])) < 1e-4,
                   n_iter=int(res.nit + res2.nit), message=str(best.message))


def case_bootstrap(left, right, x, n_boot: int, seed: int, beta0=None):
    """Nonparametric case-resampling bootstrap of beta; returns (n_boot, p) array."""
    rng = np.random.default_rng(seed)
    n = len(left)
    out = np.full((n_boot, x.shape[1]), np.nan)
    for b in range(n_boot):
        idx = rng.integers(0, n, n)
        try:
            out[b] = fit_icph(left[idx], right[idx], x[idx], beta0=beta0).beta
        except Exception:  # recorded as NaN and counted by the caller
            pass
    return out

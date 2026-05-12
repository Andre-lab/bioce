"""
Smoke tests for PyStan 3 (``import stan``) and the bioce ``stan_run`` helpers.

Requires: pip install pystan pytest
Stan-dependent tests skip automatically if ``stan`` is not installed.
"""
from __future__ import annotations

import pytest


MINIMAL_STAN = """
data {
  int<lower=1> n;
  array[n] real y;
}
parameters {
  real mu;
}
model {
  y ~ normal(mu, 1);
}
"""


def test_iterations_to_warmup_and_samples_matches_pystan2_style():
    from stan_run import iterations_to_warmup_and_samples

    w, s = iterations_to_warmup_and_samples(2000)
    assert w == 1000
    assert s == 1000
    assert w + s == 2000

    w2, s2 = iterations_to_warmup_and_samples(3)
    assert w2 >= 1 and s2 >= 1
    assert w2 + s2 == 3


def test_build_and_sample_minimal_model():
    """Compile and draw a few samples (exercises httpstan/CmdStan bridge)."""
    pytest.importorskip("stan", reason="pystan not installed (pip install pystan)")
    from stan_run import build_and_sample

    data = {"n": 4, "y": [0.0, 0.1, -0.05, 0.02]}
    fit = build_and_sample(
        MINIMAL_STAN,
        data,
        iterations=32,
        chains=2,
        njobs=2,
        random_seed=12345,
        show_progress=False,
    )
    assert "mu" in fit
    mu = fit["mu"]
    assert mu.size >= 1
    # PyStan 3: scalar params often shaped (1, num_draws)
    assert mu.ravel().shape[0] >= 4


def test_stan_utility_diagnostics_do_not_crash():
    pytest.importorskip("stan", reason="pystan not installed (pip install pystan)")
    from stan_run import build_and_sample
    import stan_utility

    data = {"n": 3, "y": [0.0, 0.0, 0.0]}
    fit = build_and_sample(
        MINIMAL_STAN,
        data,
        iterations=24,
        chains=2,
        njobs=2,
        random_seed=99,
        show_progress=False,
    )
    stan_utility.check_div(fit)
    stan_utility.check_treedepth(fit, max_depth=10)
    stan_utility.check_energy(fit)

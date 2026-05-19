"""
Compile/sample tests for HDX and XL-MS Stan models (skip if pystan missing).
"""
from __future__ import annotations

import tempfile
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def priors():
    return np.array([1.0, 1.0, 1.0])


@pytest.fixture
def tmp_dir():
    with tempfile.TemporaryDirectory() as d:
        yield Path(d)


def test_read_xl_restraints_defaults():
    from multimodal_io import read_xl_restraints, DEFAULT_XL_DMAX, DEFAULT_XL_TAU

    with tempfile.NamedTemporaryFile(mode="w", suffix=".dat", delete=False) as f:
        f.write("10 20 1\n")
        f.write("30 40 0\n")
        path = f.name
    obs, dmax, tau = read_xl_restraints(path)
    assert list(obs) == [1, 0]
    assert dmax[0] == DEFAULT_XL_DMAX
    assert tau[1] == DEFAULT_XL_TAU


def test_stan_hdx_only(priors):
    pytest.importorskip("stan")
    from stan_run import build_and_sample
    from stan_models import stan_code_HDX

    n_obs, n_structures = 6, 3
    rng = np.random.default_rng(0)
    sim = rng.uniform(0, 1, (n_obs, n_structures))
    w_true = np.array([0.5, 0.3, 0.2])
    target = sim @ w_true
    stan_dat = {
        "n_obs": n_obs,
        "n_structures": n_structures,
        "target_hdx": target,
        "target_hdxerr": np.full(n_obs, 0.05),
        "sim_hdx": sim,
        "priors": priors,
    }
    fit = build_and_sample(
        stan_code_HDX, stan_dat, iterations=40, chains=2, njobs=2, show_progress=False
    )
    assert "weights" in fit


def test_stan_xl_only(priors):
    pytest.importorskip("stan")
    from stan_run import build_and_sample
    from stan_models import stan_code_XL

    n_xl, n_structures = 4, 3
    distances = np.array([
        [10.0, 25.0, 28.0],
        [12.0, 11.0, 35.0],
        [30.0, 32.0, 31.0],
        [15.0, 16.0, 14.0],
    ])
    stan_dat = {
        "n_xl": n_xl,
        "n_structures": n_structures,
        "xl_obs": np.array([1, 1, 0, 1], dtype=np.int32),
        "d_max": np.full(n_xl, 30.0),
        "tau": np.full(n_xl, 3.0),
        "xl_distances": distances,
        "priors": priors,
    }
    fit = build_and_sample(
        stan_code_XL, stan_dat, iterations=40, chains=2, njobs=2, show_progress=False
    )
    assert "weights" in fit


def test_stan_saxs_hdx_xl(priors):
    pytest.importorskip("stan")
    from stan_run import build_and_sample
    from stan_models import stan_code_SAXS_HDX_XL, xl_posterior_predict

    n_measures, n_hdx, n_xl, n_structures = 5, 4, 3, 3
    rng = np.random.default_rng(1)
    sim_saxs = rng.uniform(0.01, 0.05, (n_measures, n_structures))
    sim_hdx = rng.uniform(0, 1, (n_hdx, n_structures))
    xl_distances = rng.uniform(8, 35, (n_xl, n_structures))
    stan_dat = {
        "n_measures": n_measures,
        "n_hdx": n_hdx,
        "n_xl": n_xl,
        "n_structures": n_structures,
        "target_saxs": sim_saxs.mean(axis=1),
        "target_saxserr": np.full(n_measures, 0.001),
        "sim_saxs": sim_saxs,
        "target_hdx": sim_hdx.mean(axis=1),
        "target_hdxerr": np.full(n_hdx, 0.05),
        "sim_hdx": sim_hdx,
        "xl_obs": np.array([1, 1, 0], dtype=np.int32),
        "d_max": np.full(n_xl, 30.0),
        "tau": np.full(n_xl, 3.0),
        "xl_distances": xl_distances,
        "priors": priors,
    }
    fit = build_and_sample(
        stan_code_SAXS_HDX_XL + xl_posterior_predict,
        stan_dat,
        iterations=40,
        chains=2,
        njobs=2,
        show_progress=False,
    )
    assert "weights" in fit
    assert "p_sat" in fit


def test_fullBayesianMultimodal_hdx_cli(tmp_dir, priors):
    pytest.importorskip("stan")
    from fullBayesianMultimodal import execute_stan_hdx

    n_obs, n_structures = 5, 3
    sim = np.ones((n_obs, n_structures)) * np.linspace(0.2, 0.8, n_structures)
    exp_path = tmp_dir / "hdx_exp.dat"
    sim_path = tmp_dir / "SimulatedHDX.txt"
    np.savetxt(exp_path, np.column_stack([sim.mean(axis=1), np.full(n_obs, 0.1)]))
    np.savetxt(sim_path, sim)
    fit = execute_stan_hdx(
        str(exp_path), str(sim_path), priors, iterations=32, chains=2, njobs=2
    )
    assert "weights" in fit

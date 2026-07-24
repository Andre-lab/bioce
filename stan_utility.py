"""
Diagnostics and helpers for PyStan 3 (``import stan``) fits.

Sampler diagnostics use CmdStan-style names ending in ``__``, indexed like
``fit["divergent__"]``. See https://pystan.readthedocs.io/en/latest/upgrading.html
"""
from __future__ import print_function

import numpy

import stan


def _sampler_as_draws_by_chain(fit, name):
    """Return array shape (num_saved_draws, num_chains) for a scalar sampler diagnostic."""
    x = numpy.asarray(fit[name])
    x = x.reshape(-1)
    num_saved = fit._draws.shape[1]
    num_chains = fit.num_chains
    return x.reshape(num_saved, num_chains, order="F")


def check_div(fit):
    """Check transitions that ended with a divergence."""
    d = numpy.asarray(fit["divergent__"]).ravel()
    n = int(d.sum())
    N = len(d)
    print(
        "{} of {} iterations ended with a divergence ({}%)".format(
            n, N, 100 * n / N if N else 0
        )
    )
    if n > 0:
        print("  Try running with larger adapt_delta to remove the divergences")


def check_treedepth(fit, max_depth=10):
    """Check transitions that hit the maximum tree depth."""
    mat = _sampler_as_draws_by_chain(fit, "treedepth__")
    depths = mat.ravel(order="C")
    n = sum(1 for x in depths if x == max_depth)
    N = len(depths)
    print(
        ("{} of {} iterations saturated the maximum tree depth of {} ({}%)").format(
            n, N, max_depth, 100 * n / N if N else 0
        )
    )
    if n > 0:
        print(
            "  Run again with max_depth passed through to sample() "
            "to avoid saturation (CmdStan: max_depth keyword)."
        )


def check_energy(fit):
    """E-BFMI from energy__ within each chain."""
    mat = _sampler_as_draws_by_chain(fit, "energy__")
    no_warning = True
    for chain_num in range(mat.shape[1]):
        energies = mat[:, chain_num]
        if len(energies) < 2:
            continue
        numer = (
            sum((energies[i] - energies[i - 1]) ** 2 for i in range(1, len(energies)))
            / len(energies)
        )
        denom = numpy.var(energies)
        if denom == 0:
            continue
        ratio = numer / denom
        if ratio < 0.2:
            print("Chain {}: E-BFMI = {}".format(chain_num, ratio))
            no_warning = False
    if no_warning:
        print("E-BFMI indicated no pathological behavior")
    else:
        print(
            "  E-BFMI below 0.2 indicates you may need to reparameterize your model"
        )


def check_n_eff(fit):
    """Not supported for PyStan 3 fits (no ``fit.summary``); use ArviZ on draws."""
    print(
        "check_n_eff: skipped under PyStan 3 (no built-in summary table). "
        "Use ArviZ or manual ESS from ``fit.to_frame()``."
    )


def check_rhat(fit):
    """Not supported for PyStan 3 fits; use ArviZ on draws."""
    print(
        "check_rhat: skipped under PyStan 3 (no built-in summary table). "
        "Use ArviZ or manual R-hat from chain-split draws."
    )


def check_all_diagnostics(fit):
    """Checks all MCMC diagnostics implemented for PyStan 3."""
    check_n_eff(fit)
    check_rhat(fit)
    check_div(fit)
    check_treedepth(fit)
    check_energy(fit)


def partition_div(fit):
    """Not ported for PyStan 3 (requires ordered unconstrained draws per transition)."""
    raise NotImplementedError(
        "partition_div is not implemented for PyStan 3 fits. "
        "Use ArviZ or CmdStanPy if you need divergent/non-divergent draw splits."
    )


def compile_model(filename, model_name=None, data=None, random_seed=None, **kwargs):
    """Compile a Stan program with ``stan.build`` (PyStan 3).

    Unlike PyStan 2, a program with a nonempty ``data`` block must receive matching
    ``data`` here. Optional disk caching of compiled models is not supported.

    See https://pystan.readthedocs.io/en/latest/upgrading.html
    """
    with open(filename) as f:
        model_code = f.read()
    payload = {} if data is None else data
    return stan.build(
        model_code, data=payload, random_seed=random_seed
    )

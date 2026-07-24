"""
Bayesian ensemble inference with HDX-MS and/or XL-MS likelihoods (PyStan 3).

Combines with existing SAXS inputs using the same file layouts as fullBayesian.py.
"""
from __future__ import print_function

import optparse
import os

import numpy as np
import stan_run
import stan_utility
from bioce_statistics import JensenShannonDiv, mean_for_weights
from multimodal_io import (
    check_sim_matrix,
    prepare_saxs_likelihood_inputs,
    read_hdx_experimental,
    read_matrix,
    read_xl_restraints,
)
from stan_models import (
    stan_code_HDX,
    stan_code_HDX_XL,
    stan_code_SAXS_HDX,
    stan_code_SAXS_HDX_XL,
    stan_code_SAXS_XL,
    stan_code_XL,
    stan_code_XL_FP,
    xl_posterior_predict,
)


def _plot_weights(fit, prefix="stan"):
    stan_run.plot_parameter_marginals(fit, "weights", "{}_weights.png".format(prefix), dpi=300)


def execute_stan_hdx(hdx_exp, sim_hdx, priors, iterations, chains, njobs):
    target_hdx, target_hdxerr = read_hdx_experimental(hdx_exp)
    sim = read_matrix(sim_hdx)
    n_structures = check_sim_matrix(sim, target_hdx.size, "HDX")
    stan_dat = {
        "n_obs": int(target_hdx.size),
        "n_structures": int(n_structures),
        "target_hdx": target_hdx,
        "target_hdxerr": target_hdxerr,
        "sim_hdx": sim,
        "priors": priors,
    }
    print("Starting HDX-only inference ({} obs, {} structures)".format(
        stan_dat["n_obs"], n_structures
    ))
    fit = stan_run.build_and_sample(
        stan_code_HDX, stan_dat, iterations, chains, njobs=njobs
    )
    _plot_weights(fit, "hdx")
    return fit


def execute_stan_xl(xl_restraints, sim_xl, priors, iterations, chains, njobs, use_fp=False):
    xl_obs, d_max, tau = read_xl_restraints(xl_restraints)
    sim = read_matrix(sim_xl)
    n_structures = check_sim_matrix(sim, xl_obs.size, "XL")
    stan_dat = {
        "n_xl": int(xl_obs.size),
        "n_structures": int(n_structures),
        "xl_obs": xl_obs,
        "d_max": d_max,
        "tau": tau,
        "xl_distances": sim,
        "priors": priors,
    }
    code = stan_code_XL_FP if use_fp else stan_code_XL + xl_posterior_predict
    print("Starting XL-only inference ({} links, {} structures)".format(
        stan_dat["n_xl"], n_structures
    ))
    fit = stan_run.build_and_sample(code, stan_dat, iterations, chains, njobs=njobs)
    _plot_weights(fit, "xl")
    return fit


def execute_stan_saxs_hdx(
    experimental, simulated, hdx_exp, sim_hdx, priors, iterations, chains, njobs
):
    experimental, simulated = prepare_saxs_likelihood_inputs(experimental, simulated)
    target_hdx, target_hdxerr = read_hdx_experimental(hdx_exp)
    sim_h = read_matrix(sim_hdx)
    check_sim_matrix(sim_h, target_hdx.size, "HDX")
    stan_dat = {
        "n_measures": int(experimental.shape[0]),
        "n_hdx": int(target_hdx.size),
        "n_structures": int(simulated.shape[1]),
        "target_saxs": experimental[:, 1],
        "target_saxserr": experimental[:, 2],
        "sim_saxs": simulated,
        "target_hdx": target_hdx,
        "target_hdxerr": target_hdxerr,
        "sim_hdx": sim_h,
        "priors": priors,
    }
    if sim_h.shape[1] != stan_dat["n_structures"]:
        raise ValueError("SAXS and HDX simulated matrices have different structure counts")
    print("Starting SAXS+HDX inference")
    fit = stan_run.build_and_sample(
        stan_code_SAXS_HDX, stan_dat, iterations, chains, njobs=njobs
    )
    _plot_weights(fit, "saxs_hdx")
    stan_run.plot_parameter_marginals(fit, "scale", "saxs_hdx_scale.png", dpi=300)
    return fit


def execute_stan_saxs_xl(
    experimental,
    simulated,
    xl_restraints,
    sim_xl,
    priors,
    iterations,
    chains,
    njobs,
):
    experimental, simulated = prepare_saxs_likelihood_inputs(experimental, simulated)
    xl_obs, d_max, tau = read_xl_restraints(xl_restraints)
    sim_x = read_matrix(sim_xl)
    check_sim_matrix(sim_x, xl_obs.size, "XL")
    stan_dat = {
        "n_measures": int(experimental.shape[0]),
        "n_xl": int(xl_obs.size),
        "n_structures": int(simulated.shape[1]),
        "target_saxs": experimental[:, 1],
        "target_saxserr": experimental[:, 2],
        "sim_saxs": simulated,
        "xl_obs": xl_obs,
        "d_max": d_max,
        "tau": tau,
        "xl_distances": sim_x,
        "priors": priors,
    }
    if sim_x.shape[1] != stan_dat["n_structures"]:
        raise ValueError("SAXS and XL simulated matrices have different structure counts")
    print("Starting SAXS+XL inference")
    code = stan_code_SAXS_XL + xl_posterior_predict
    fit = stan_run.build_and_sample(code, stan_dat, iterations, chains, njobs=njobs)
    _plot_weights(fit, "saxs_xl")
    stan_run.plot_parameter_marginals(fit, "scale", "saxs_xl_scale.png", dpi=300)
    return fit


def execute_stan_saxs_hdx_xl(
    experimental,
    simulated,
    hdx_exp,
    sim_hdx,
    xl_restraints,
    sim_xl,
    priors,
    iterations,
    chains,
    njobs,
):
    experimental, simulated = prepare_saxs_likelihood_inputs(experimental, simulated)
    target_hdx, target_hdxerr = read_hdx_experimental(hdx_exp)
    xl_obs, d_max, tau = read_xl_restraints(xl_restraints)
    sim_h = read_matrix(sim_hdx)
    sim_x = read_matrix(sim_xl)
    n_structures = int(simulated.shape[1])
    check_sim_matrix(sim_h, target_hdx.size, "HDX")
    check_sim_matrix(sim_x, xl_obs.size, "XL")
    if sim_h.shape[1] != n_structures or sim_x.shape[1] != n_structures:
        raise ValueError("All simulated matrices must have the same number of columns")
    stan_dat = {
        "n_measures": int(experimental.shape[0]),
        "n_hdx": int(target_hdx.size),
        "n_xl": int(xl_obs.size),
        "n_structures": n_structures,
        "target_saxs": experimental[:, 1],
        "target_saxserr": experimental[:, 2],
        "sim_saxs": simulated,
        "target_hdx": target_hdx,
        "target_hdxerr": target_hdxerr,
        "sim_hdx": sim_h,
        "xl_obs": xl_obs,
        "d_max": d_max,
        "tau": tau,
        "xl_distances": sim_x,
        "priors": priors,
    }
    print("Starting SAXS+HDX+XL inference")
    code = stan_code_SAXS_HDX_XL + xl_posterior_predict
    fit = stan_run.build_and_sample(code, stan_dat, iterations, chains, njobs=njobs)
    _plot_weights(fit, "saxs_hdx_xl")
    stan_run.plot_parameter_marginals(fit, "scale", "saxs_hdx_xl_scale.png", dpi=300)
    return fit


def execute_stan_hdx_xl(hdx_exp, sim_hdx, xl_restraints, sim_xl, priors, iterations, chains, njobs):
    target_hdx, target_hdxerr = read_hdx_experimental(hdx_exp)
    xl_obs, d_max, tau = read_xl_restraints(xl_restraints)
    sim_h = read_matrix(sim_hdx)
    sim_x = read_matrix(sim_xl)
    n_structures = check_sim_matrix(sim_h, target_hdx.size, "HDX")
    if sim_x.shape[1] != n_structures:
        raise ValueError("HDX and XL simulated matrices have different structure counts")
    check_sim_matrix(sim_x, xl_obs.size, "XL")
    stan_dat = {
        "n_hdx": int(target_hdx.size),
        "n_xl": int(xl_obs.size),
        "n_structures": int(n_structures),
        "target_hdx": target_hdx,
        "target_hdxerr": target_hdxerr,
        "sim_hdx": sim_h,
        "xl_obs": xl_obs,
        "d_max": d_max,
        "tau": tau,
        "xl_distances": sim_x,
        "priors": priors,
    }
    print("Starting HDX+XL inference")
    code = stan_code_HDX_XL + xl_posterior_predict
    fit = stan_run.build_and_sample(code, stan_dat, iterations, chains, njobs=njobs)
    _plot_weights(fit, "hdx_xl")
    return fit


def print_weight_summary(fit, file_names=None):
    weights = mean_for_weights(fit)
    if file_names is not None:
        for index, fname in enumerate(file_names):
            print(fname, weights[index])
    else:
        print("Posterior mean weights:", weights)
    return weights


def read_file_safe(filename, dtype="float64"):
    try:
        return np.genfromtxt(filename, dtype=dtype)
    except IOError as err:
        print(os.strerror(err.errno))
        raise


if __name__ == "__main__":
    doc = """
        Bayesian inference with HDX-MS and/or XL-MS (optionally with SAXS).
        Usage: python fullBayesianMultimodal.py --help
    """
    print(doc)
    usage = "usage: %prog [options]"
    parser = optparse.OptionParser(usage=usage, version="0.1")

    parser.add_option("-p", "--priors", dest="priors_file", default=None,
                      help="Dirichlet prior weights (one per structure)")
    parser.add_option("-f", "--file_names", dest="names_file", default=None,
                      help="Structure names (optional, for printed output)")
    parser.add_option("-i", "--iterations", dest="iterations", default=2000, type="int")
    parser.add_option("-j", "--jobs", dest="njobs", default=4, type="int")
    parser.add_option("-c", "--chains", dest="chains", default=4, type="int")

    parser.add_option("-e", "--experimental", dest="experimental_file", default=None,
                      help="Experimental SAXS (q, I, sigma) — required for SAXS modes")
    parser.add_option("-s", "--simulated", dest="simulated_file", default=None,
                      help="Simulated SAXS matrix")

    parser.add_option("-H", "--hdx_experimental", dest="hdx_exp", default=None,
                      help="HDX uptake file (uptake sigma per line)")
    parser.add_option("-S", "--hdx_simulated", dest="hdx_sim", default=None,
                      help="Simulated HDX matrix")

    parser.add_option("-X", "--xl_restraints", dest="xl_restraints", default=None,
                      help="Crosslink restraint list (res_i res_j z [d_max] [tau])")
    parser.add_option("-D", "--xl_distances", dest="xl_sim", default=None,
                      help="Simulated XL distance matrix")
    parser.add_option("--xl-fp-mixture", dest="xl_fp", action="store_true", default=False,
                      help="XL-only: use false-positive mixture model")

    options, _ = parser.parse_args()

    if not options.priors_file:
        parser.error("-p/--priors is required")

    priors = read_file_safe(options.priors_file)
    file_names = None
    if options.names_file:
        file_names = read_file_safe(options.names_file, dtype="unicode")

    has_saxs = options.experimental_file and options.simulated_file
    has_hdx = options.hdx_exp and options.hdx_sim
    has_xl = options.xl_restraints and options.xl_sim

    if not (has_hdx or has_xl):
        parser.error("Provide HDX (-H/-S) and/or XL (-X/-D) inputs")

    iterations = options.iterations
    chains = options.chains
    njobs = options.njobs

    if has_saxs and has_hdx and has_xl:
        experimental = read_file_safe(options.experimental_file)
        simulated = read_file_safe(options.simulated_file)
        fit = execute_stan_saxs_hdx_xl(
            experimental, simulated,
            options.hdx_exp, options.hdx_sim,
            options.xl_restraints, options.xl_sim,
            priors, iterations, chains, njobs,
        )
    elif has_saxs and has_hdx:
        experimental = read_file_safe(options.experimental_file)
        simulated = read_file_safe(options.simulated_file)
        fit = execute_stan_saxs_hdx(
            experimental, simulated,
            options.hdx_exp, options.hdx_sim,
            priors, iterations, chains, njobs,
        )
    elif has_saxs and has_xl:
        experimental = read_file_safe(options.experimental_file)
        simulated = read_file_safe(options.simulated_file)
        fit = execute_stan_saxs_xl(
            experimental, simulated,
            options.xl_restraints, options.xl_sim,
            priors, iterations, chains, njobs,
        )
    elif has_hdx and has_xl:
        fit = execute_stan_hdx_xl(
            options.hdx_exp, options.hdx_sim,
            options.xl_restraints, options.xl_sim,
            priors, iterations, chains, njobs,
        )
    elif has_hdx:
        fit = execute_stan_hdx(
            options.hdx_exp, options.hdx_sim,
            priors, iterations, chains, njobs,
        )
    elif has_xl:
        fit = execute_stan_xl(
            options.xl_restraints, options.xl_sim,
            priors, iterations, chains, njobs,
            use_fp=options.xl_fp,
        )
    else:
        parser.error("Unrecognized modality combination")

    print_weight_summary(fit, file_names)
    stan_utility.check_treedepth(fit)
    stan_utility.check_energy(fit)
    stan_utility.check_div(fit)

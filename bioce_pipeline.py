"""
End-to-end pipeline: PDBs + experimental data → observables → Stan inference.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

import numpy as np

from bioce_statistics import calculateChiCrysol, JensenShannonDiv, mean_for_weights
from fullBayesian import calculate_stats, combine_curve, execute_stan
from fullBayesianMultimodal import (
    execute_stan_hdx,
    execute_stan_hdx_xl,
    execute_stan_saxs_hdx,
    execute_stan_saxs_hdx_xl,
    execute_stan_saxs_xl,
    execute_stan_xl,
)
from structure_observables import (
    SaxsCalcOptions,
    extract_pdbs,
    generate_hdx_matrix,
    generate_saxs_matrix,
    generate_xl_distance_matrix,
    parse_hdx_experimental,
    parse_hdx_peptides,
    parse_xl_restraints,
    write_hdx_experimental,
)


@dataclass
class PipelineConfig:
    work_dir: Path
    use_saxs: bool = True
    use_hdx: bool = False
    use_xl: bool = False
    iterations: int = 400
    chains: int = 2
    njobs: int = 2
    saxs_experimental: Optional[Path] = None
    saxs_backend: Optional[str] = None
    saxs_options: Optional[SaxsCalcOptions] = None
    hdx_peptide_lines: Optional[List[str]] = None
    hdx_exp_lines: Optional[List[str]] = None
    xl_restraint_lines: Optional[List[str]] = None
    xl_fp_mixture: bool = False


@dataclass
class PipelineResult:
    fit: Any
    work_dir: Path
    structure_names: List[str]
    bayesian_weights: np.ndarray
    saxs_chi2: Optional[float] = None
    jsd: Optional[float] = None
    hdx_rmse: Optional[float] = None
    xl_mean_psat: Optional[float] = None
    plots: Dict[str, Path] = field(default_factory=dict)
    tables: Dict[str, Any] = field(default_factory=dict)


def _read_experimental_saxs(path: Path) -> np.ndarray:
    return np.genfromtxt(path, dtype=np.float64)


def _uniform_priors(n: int) -> np.ndarray:
    """Dirichlet concentration α_k = 1 (uniform on the simplex).

    Values α < 1 (e.g. 1/n) favour sparse corner solutions and often leave
    short multi-chain runs stuck in different modes (bimodal pooled histograms).
    """
    return np.ones(n)


def prepare_from_pdbs(
    pdb_uploads,
    config: PipelineConfig,
) -> Dict[str, Path]:
    """Extract PDBs and write simulated observable matrices into work_dir."""
    config.work_dir.mkdir(parents=True, exist_ok=True)
    pdb_dir = config.work_dir / "pdbs"
    paths = extract_pdbs(pdb_uploads, pdb_dir)
    n = len(paths)
    names = [p.stem for p in paths]
    artifacts: Dict[str, Path] = {"pdb_dir": pdb_dir}

    priors = _uniform_priors(n)
    priors_path = config.work_dir / "weights.txt"
    np.savetxt(priors_path, priors, fmt="%.8g")
    names_path = config.work_dir / "structures.txt"
    with open(names_path, "w") as handle:
        handle.write(" ".join(names) + "\n")
    artifacts["priors"] = priors_path
    artifacts["names"] = names_path

    if config.use_saxs:
        if not config.saxs_experimental:
            raise ValueError("SAXS experimental file required.")
        sim_p, w_p, n_p, _ = generate_saxs_matrix(
            paths,
            config.saxs_experimental,
            config.work_dir / "saxs",
            backend=config.saxs_backend,
            options=config.saxs_options,
        )
        artifacts["sim_saxs"] = sim_p
        artifacts["priors"] = w_p
        artifacts["names"] = n_p
        shutil_copy_exp = config.work_dir / "saxs" / config.saxs_experimental.name
        artifacts["exp_saxs"] = shutil_copy_exp

    if config.use_xl:
        if not config.xl_restraint_lines:
            raise ValueError("XL restraints required.")
        records = parse_xl_restraints(config.xl_restraint_lines)
        xl_p, sim_xl, _ = generate_xl_distance_matrix(
            paths, records, config.work_dir / "xl"
        )
        artifacts["xl_restraints"] = xl_p
        artifacts["sim_xl"] = sim_xl

    if config.use_hdx:
        if not config.hdx_peptide_lines or not config.hdx_exp_lines:
            raise ValueError("HDX peptides and experimental data required.")
        peptides = parse_hdx_peptides(config.hdx_peptide_lines)
        uptake, sigma, pep_idx = parse_hdx_experimental(
            config.hdx_exp_lines, len(peptides)
        )
        hdx_dir = config.work_dir / "hdx"
        hdx_dir.mkdir(parents=True, exist_ok=True)
        hdx_exp_path = hdx_dir / "hdx_exp.dat"
        write_hdx_experimental(uptake, sigma, hdx_exp_path)
        if config.hdx_peptide_lines:
            (hdx_dir / "hdx_peptides.txt").write_text(
                "\n".join(config.hdx_peptide_lines) + "\n"
            )
        if config.hdx_exp_lines:
            (hdx_dir / "hdx_exp_timeseries.txt").write_text(
                "\n".join(config.hdx_exp_lines) + "\n"
            )
        sim_h, _ = generate_hdx_matrix(
            paths, peptides, config.work_dir / "hdx", pep_indices=pep_idx
        )
        artifacts["hdx_exp"] = hdx_exp_path
        artifacts["sim_hdx"] = sim_h

    return artifacts


def run_inference(
    config: PipelineConfig,
    artifacts: Dict[str, Path],
) -> PipelineResult:
    """Run Stan after prepare_from_pdbs."""
    work = config.work_dir
    old_cwd = os.getcwd()
    os.chdir(work)
    try:
        priors = np.genfromtxt(artifacts["priors"])
        names = open(artifacts["names"]).read().split()

        has_saxs = config.use_saxs and "sim_saxs" in artifacts
        has_hdx = config.use_hdx and "sim_hdx" in artifacts
        has_xl = config.use_xl and "sim_xl" in artifacts

        it, ch, nj = config.iterations, config.chains, config.njobs

        if has_saxs and has_hdx and has_xl:
            exp = _read_experimental_saxs(artifacts["exp_saxs"])
            sim = np.genfromtxt(artifacts["sim_saxs"])
            fit = execute_stan_saxs_hdx_xl(
                exp, sim,
                str(artifacts["hdx_exp"]), str(artifacts["sim_hdx"]),
                str(artifacts["xl_restraints"]), str(artifacts["sim_xl"]),
                priors, it, ch, nj,
            )
            prefix = "saxs_hdx_xl"
        elif has_saxs and has_hdx:
            exp = _read_experimental_saxs(artifacts["exp_saxs"])
            sim = np.genfromtxt(artifacts["sim_saxs"])
            fit = execute_stan_saxs_hdx(
                exp, sim,
                str(artifacts["hdx_exp"]), str(artifacts["sim_hdx"]),
                priors, it, ch, nj,
            )
            prefix = "saxs_hdx"
        elif has_saxs and has_xl:
            exp = _read_experimental_saxs(artifacts["exp_saxs"])
            sim = np.genfromtxt(artifacts["sim_saxs"])
            fit = execute_stan_saxs_xl(
                exp, sim,
                str(artifacts["xl_restraints"]), str(artifacts["sim_xl"]),
                priors, it, ch, nj,
            )
            prefix = "saxs_xl"
        elif has_hdx and has_xl:
            fit = execute_stan_hdx_xl(
                str(artifacts["hdx_exp"]), str(artifacts["sim_hdx"]),
                str(artifacts["xl_restraints"]), str(artifacts["sim_xl"]),
                priors, it, ch, nj,
            )
            prefix = "hdx_xl"
        elif has_saxs:
            exp = _read_experimental_saxs(artifacts["exp_saxs"])
            sim = np.genfromtxt(artifacts["sim_saxs"])
            fit = execute_stan(exp, sim, priors, it, ch, nj)
            prefix = "saxs"
        elif has_hdx:
            fit = execute_stan_hdx(
                str(artifacts["hdx_exp"]), str(artifacts["sim_hdx"]),
                priors, it, ch, nj,
            )
            prefix = "hdx"
        elif has_xl:
            fit = execute_stan_xl(
                str(artifacts["xl_restraints"]), str(artifacts["sim_xl"]),
                priors, it, ch, nj, use_fp=config.xl_fp_mixture,
            )
            prefix = "xl"
        else:
            raise ValueError("No modality enabled.")

        weights = np.asarray(mean_for_weights(fit))
        result = PipelineResult(
            fit=fit,
            work_dir=work,
            structure_names=names,
            bayesian_weights=weights,
        )

        plots = {}
        for name in (
            "{}_weights.png".format(prefix),
            "stan_weights.png",
            "{}_scale.png".format(prefix),
            "stan_scale.png",
        ):
            p = work / name
            if p.exists():
                plots["weights" if "weight" in name else "scale"] = p

        if has_saxs:
            exp = _read_experimental_saxs(artifacts["exp_saxs"])
            sim = np.genfromtxt(artifacts["sim_saxs"])
            bw, jsd, chi2 = calculate_stats(fit, exp, sim)
            result.bayesian_weights = bw
            result.jsd = float(jsd)
            result.saxs_chi2 = float(chi2)
            curve_path = work / "bayesianEstimateCurve.txt"
            if curve_path.exists():
                plots["saxs_fit"] = curve_path

        if has_hdx:
            from multimodal_io import read_hdx_experimental

            tu, _ = read_hdx_experimental(str(artifacts["hdx_exp"]))
            sim_h = np.genfromtxt(artifacts["sim_hdx"])
            pred = sim_h @ result.bayesian_weights
            result.hdx_rmse = float(np.sqrt(np.mean((tu - pred) ** 2)))

            hdx_pep_path = work / "hdx" / "hdx_peptides.txt"
            hdx_exp_src = work / "hdx" / "hdx_exp_timeseries.txt"
            if hdx_pep_path.exists() and hdx_exp_src.exists():
                from hdx_plots import load_hdx_dataset, load_predictions_from_sim, save_all_hdx_plots

                hdx_ds = load_hdx_dataset(hdx_pep_path, hdx_exp_src)
                load_predictions_from_sim(hdx_ds, sim_h, result.bayesian_weights)
                hdx_plot_dir = work / "hdx_plots"
                for key, path in save_all_hdx_plots(hdx_ds, hdx_plot_dir).items():
                    plots["hdx_{}".format(key)] = path

        if has_xl and "p_sat" in fit:
            psat = np.asarray(fit["p_sat"])
            result.xl_mean_psat = float(np.mean(psat))
            result.tables["xl_psat"] = np.mean(psat, axis=1)

        result.plots = plots
        result.tables["weights"] = {
            "structure": names,
            "weight": result.bayesian_weights,
        }
        return result
    finally:
        os.chdir(old_cwd)


def run_full_pipeline(pdb_uploads, config: PipelineConfig) -> PipelineResult:
    artifacts = prepare_from_pdbs(pdb_uploads, config)
    return run_inference(config, artifacts)

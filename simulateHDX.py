#!/usr/bin/env python3
"""
Simulate HDX-MS experimental data from a weighted PDB ensemble.

Targets Yadav et al. 2022 apo nsp7-11 continuous-labeling HDX (PXD033698):
default labeling times 0, 10, 30, 60, 300, 900, 3600 s.

Structure predictions use mean peptide relative SASA (Shrake-Rupley) as the
equilibrium exchangeability proxy, with exponential continuous-labeling kinetics.
Weighted ensemble means are perturbed with configurable Gaussian noise; per-
observation uncertainties follow Workbench-style rules.

Usage:
  # Manifest: one PDB path and weight per line
  python simulateHDX.py ensemble.txt --peptides hdx_peptides.txt -o sim_hdx/

  # Directory + weights file (same order as sorted *.pdb)
  python simulateHDX.py --pdb-dir models/ --weights weights.txt \\
      --peptides hdx_peptides.txt -o sim_hdx/ --seed 42

  # Custom times and noise
  python simulateHDX.py ensemble.txt --peptides peptides.txt \\
      --times 0 60 3600 --sigma-mode yadav --uptake-noise 0.02

See docs/HDX_PXD033698_nsp7-11.md.
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path
from typing import List, Optional, Sequence, Tuple

import numpy as np

from structure_observables import (
    parse_hdx_peptides,
    peptide_mean_relative_sasa,
    write_hdx_experimental,
)

# Yadav et al. 2022 PXD033698 apo nsp7-11 continuous-labeling time points (seconds).
YADAV_LABELING_TIMES_SEC = [0, 10, 30, 60, 300, 900, 3600]


def parse_manifest(path: Path) -> List[Tuple[Path, float]]:
    """Each non-comment line: pdb_path [weight]. Weights normalized to sum 1."""
    entries: List[Tuple[Path, float]] = []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 1:
            continue
        pdb_path = Path(parts[0]).expanduser()
        if not pdb_path.is_file():
            raise FileNotFoundError("PDB not found: {}".format(pdb_path))
        weight = float(parts[1]) if len(parts) > 1 else 1.0
        entries.append((pdb_path.resolve(), weight))
    if not entries:
        raise ValueError("No PDB entries in manifest {}".format(path))
    total = sum(w for _, w in entries)
    if total <= 0:
        raise ValueError("Manifest weights must sum to a positive value")
    return [(p, w / total) for p, w in entries]


def load_ensemble_from_dir(pdb_dir: Path, weights_path: Optional[Path]) -> List[Tuple[Path, float]]:
    pdbs = sorted(pdb_dir.glob("*.pdb")) + sorted(pdb_dir.glob("*.PDB"))
    seen = set()
    unique: List[Path] = []
    for p in pdbs:
        key = str(p.resolve())
        if key not in seen:
            seen.add(key)
            unique.append(p.resolve())
    if not unique:
        raise ValueError("No PDB files in {}".format(pdb_dir))

    if weights_path is None:
        w = 1.0 / len(unique)
        return [(p, w) for p in unique]

    weights = np.atleast_1d(np.genfromtxt(weights_path, dtype=np.float64))
    if weights.size != len(unique):
        raise ValueError(
            "weights.txt has {} values but {} PDB files in {}".format(
                weights.size, len(unique), pdb_dir
            )
        )
    total = float(weights.sum())
    if total <= 0:
        raise ValueError("weights must sum to a positive value")
    weights = weights / total
    return list(zip(unique, weights.tolist()))


def kinetic_fractional_uptake(u_max: float, time_sec: float, k_ref: float) -> float:
    """Continuous-labeling HDX: D(t) = D_eq * (1 - exp(-k_eff * t))."""
    if time_sec <= 0:
        return 0.0
    u_max = float(np.clip(u_max, 0.0, 1.0))
    k_eff = k_ref * (0.05 + 0.95 * u_max)
    return float(u_max * (1.0 - np.exp(-k_eff * time_sec)))


def build_observations(
    peptides: Sequence[dict],
    times_sec: Sequence[float],
) -> List[dict]:
    obs = []
    for pep_idx, pep in enumerate(peptides):
        for t in times_sec:
            obs.append({
                "pep_idx": pep_idx,
                "time": float(t),
                "chain": pep["chain"],
                "start": pep["start"],
                "end": pep["end"],
            })
    return obs


def compute_structure_uptake(
    pdb_path: Path,
    peptide: dict,
    time_sec: float,
    k_ref: float,
) -> float:
    u_max = peptide_mean_relative_sasa(
        pdb_path, peptide["chain"], peptide["start"], peptide["end"]
    )
    return kinetic_fractional_uptake(u_max, time_sec, k_ref)


def build_simulated_matrix(
    ensemble: Sequence[Tuple[Path, float]],
    peptides: Sequence[dict],
    times_sec: Sequence[float],
    k_ref: float,
) -> Tuple[np.ndarray, List[str]]:
    """Rows = peptide×time observations, columns = structures (no weights applied)."""
    observations = build_observations(peptides, times_sec)
    n_obs = len(observations)
    n_struct = len(ensemble)
    sim = np.zeros((n_obs, n_struct))
    labels = []
    for j, (pdb_path, _) in enumerate(ensemble):
        labels.append(pdb_path.stem)
        for i, obs in enumerate(observations):
            pep = peptides[obs["pep_idx"]]
            sim[i, j] = compute_structure_uptake(pdb_path, pep, obs["time"], k_ref)
    return sim, labels


def weighted_ensemble_uptake(sim: np.ndarray, weights: Sequence[float]) -> np.ndarray:
    w = np.asarray(weights, dtype=np.float64)
    if w.shape[0] != sim.shape[1]:
        raise ValueError("Weight count ({}) != structure count ({})".format(
            w.shape[0], sim.shape[1]
        ))
    if not np.isclose(w.sum(), 1.0, atol=1e-6):
        w = w / w.sum()
    return sim @ w


def compute_sigma(
    uptake: np.ndarray,
    mode: str,
    sigma_value: float,
    sigma_fraction: float,
    sigma_floor: float,
    sigma_scale: float,
) -> np.ndarray:
    uptake = np.asarray(uptake, dtype=np.float64)
    if mode == "yadav":
        sigma = np.maximum(sigma_floor, sigma_fraction * uptake)
    elif mode == "relative":
        sigma = sigma_fraction * np.maximum(uptake, sigma_floor) + sigma_value
    elif mode == "constant":
        sigma = np.full_like(uptake, sigma_value)
    elif mode == "manual":
        sigma = np.full_like(uptake, sigma_value)
    else:
        raise ValueError("Unknown sigma mode: {}".format(mode))
    return np.maximum(sigma_scale * sigma, sigma_floor)


def apply_uptake_noise(
    uptake: np.ndarray,
    rng: np.random.Generator,
    std: float,
    clip: bool,
) -> np.ndarray:
    if std <= 0:
        return uptake.copy()
    noisy = uptake + rng.normal(0.0, std, size=uptake.shape)
    if clip:
        noisy = np.clip(noisy, 0.0, 1.0)
    return noisy


def write_hdx_exp_timeseries(path: Path, observations: Sequence[dict]) -> None:
    with open(path, "w") as handle:
        for obs in observations:
            handle.write(
                "{} {} {:.6f} {:.6f}\n".format(
                    obs["pep_idx"],
                    obs["time"],
                    obs["uptake"],
                    obs["sigma"],
                )
            )


def write_structures_file(path: Path, labels: Sequence[str]) -> None:
    with open(path, "w") as handle:
        handle.write(" ".join(labels) + "\n")


def copy_peptides_file(src: Path, dest: Path) -> None:
    shutil.copy2(src, dest)


def simulate_hdx(
    ensemble: List[Tuple[Path, float]],
    peptides: List[dict],
    times_sec: Sequence[float],
    out_dir: Path,
    peptides_src: Path,
    k_ref: float = 0.01,
    sigma_mode: str = "yadav",
    sigma_value: float = 0.05,
    sigma_fraction: float = 0.1,
    sigma_floor: float = 0.03,
    sigma_scale: float = 1.0,
    uptake_noise: float = 0.0,
    seed: Optional[int] = None,
    clip_uptake: bool = True,
    write_simulated: bool = True,
) -> dict:
    """
    Run simulation; write bioce HDX artifacts under out_dir.

    Returns dict with arrays and output paths.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)

    sim, labels = build_simulated_matrix(ensemble, peptides, times_sec, k_ref)
    weights = [w for _, w in ensemble]
    true_uptake = weighted_ensemble_uptake(sim, weights)
    noisy_uptake = apply_uptake_noise(true_uptake, rng, uptake_noise, clip_uptake)
    sigma = compute_sigma(
        noisy_uptake,
        sigma_mode,
        sigma_value,
        sigma_fraction,
        sigma_floor,
        sigma_scale,
    )

    observations = build_observations(peptides, times_sec)
    for i, obs in enumerate(observations):
        obs["uptake"] = float(noisy_uptake[i])
        obs["sigma"] = float(sigma[i])

    peptides_out = out_dir / "hdx_peptides.txt"
    copy_peptides_file(peptides_src, peptides_out)

    exp_txt = out_dir / "hdx_exp.txt"
    write_hdx_exp_timeseries(exp_txt, observations)

    exp_dat = out_dir / "hdx_exp.dat"
    write_hdx_experimental(noisy_uptake, sigma, exp_dat)

    true_path = out_dir / "true_uptake.txt"
    np.savetxt(true_path, true_uptake, fmt="%.8g")

    weights_path = out_dir / "weights.txt"
    np.savetxt(weights_path, weights, fmt="%.8g")

    structures_path = out_dir / "structures.txt"
    write_structures_file(structures_path, labels)

    artifacts = {
        "peptides": peptides_out,
        "hdx_exp": exp_txt,
        "hdx_exp_dat": exp_dat,
        "true_uptake": true_path,
        "weights": weights_path,
        "structures": structures_path,
        "simulated": None,
        "true_uptake_arr": true_uptake,
        "noisy_uptake_arr": noisy_uptake,
        "sigma_arr": sigma,
        "sim_matrix": sim,
    }

    if write_simulated:
        sim_path = out_dir / "SimulatedHDX.txt"
        np.savetxt(sim_path, sim, fmt="%.8g")
        artifacts["simulated"] = sim_path

    return artifacts


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Simulate HDX-MS data from a weighted PDB ensemble (PXD033698-style)."
    )
    parser.add_argument(
        "manifest",
        nargs="?",
        type=Path,
        help="Manifest file: pdb_path [weight] per line",
    )
    parser.add_argument(
        "--pdb-dir",
        type=Path,
        help="Directory of PDB files (use with --weights or uniform priors)",
    )
    parser.add_argument(
        "--weights",
        type=Path,
        help="One weight per line; order matches sorted PDBs in --pdb-dir",
    )
    parser.add_argument(
        "--peptides",
        type=Path,
        required=True,
        help="hdx_peptides.txt (chain start end per line)",
    )
    parser.add_argument(
        "-o", "--output-dir",
        type=Path,
        default=Path("simulated_hdx"),
        help="Output directory [default: simulated_hdx]",
    )
    parser.add_argument(
        "--times",
        type=float,
        nargs="+",
        default=YADAV_LABELING_TIMES_SEC,
        help="Labeling times in seconds [default: PXD033698 Yadav set]",
    )
    parser.add_argument(
        "--k-ref",
        type=float,
        default=0.01,
        help="Reference exchange rate for kinetic model (1/s) [default: 0.01]",
    )
    parser.add_argument(
        "--sigma-mode",
        choices=("yadav", "relative", "constant", "manual"),
        default="yadav",
        help="How to set per-observation sigma [default: yadav = max(floor, fraction*uptake)]",
    )
    parser.add_argument(
        "--sigma-value",
        type=float,
        default=0.05,
        help="Base sigma for constant/manual/relative modes [default: 0.05]",
    )
    parser.add_argument(
        "--sigma-fraction",
        type=float,
        default=0.1,
        help="Relative sigma fraction of uptake (yadav/relative) [default: 0.1]",
    )
    parser.add_argument(
        "--sigma-floor",
        type=float,
        default=0.03,
        help="Minimum sigma [default: 0.03]",
    )
    parser.add_argument(
        "--sigma-scale",
        type=float,
        default=1.0,
        help="Global multiplier on computed sigma [default: 1.0]",
    )
    parser.add_argument(
        "--uptake-noise",
        type=float,
        default=0.0,
        help="Gaussian std added to weighted uptake before writing exp data [default: 0]",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=None,
        help="RNG seed for uptake noise (reproducible synthetic data)",
    )
    parser.add_argument(
        "--no-clip",
        action="store_true",
        help="Do not clip noisy uptake to [0, 1]",
    )
    parser.add_argument(
        "--no-simulated-matrix",
        action="store_true",
        help="Skip writing SimulatedHDX.txt",
    )
    args = parser.parse_args(argv)

    if args.manifest and args.pdb_dir:
        parser.error("Provide either manifest or --pdb-dir, not both")
    if not args.manifest and not args.pdb_dir:
        parser.error("Provide manifest file or --pdb-dir")

    peptide_lines = args.peptides.read_text().splitlines()
    peptides = parse_hdx_peptides(peptide_lines)

    if args.manifest:
        ensemble = parse_manifest(args.manifest)
    else:
        ensemble = load_ensemble_from_dir(args.pdb_dir, args.weights)

    times = sorted(set(float(t) for t in args.times))
    artifacts = simulate_hdx(
        ensemble,
        peptides,
        times,
        args.output_dir,
        args.peptides,
        k_ref=args.k_ref,
        sigma_mode=args.sigma_mode,
        sigma_value=args.sigma_value,
        sigma_fraction=args.sigma_fraction,
        sigma_floor=args.sigma_floor,
        sigma_scale=args.sigma_scale,
        uptake_noise=args.uptake_noise,
        seed=args.seed,
        clip_uptake=not args.no_clip,
        write_simulated=not args.no_simulated_matrix,
    )

    n_obs = len(artifacts["true_uptake_arr"])
    n_pep = len(peptides)
    n_time = len(times)
    print(
        "Simulated HDX: {} structures, {} peptides, {} time points → {} observations".format(
            len(ensemble), n_pep, n_time, n_obs
        )
    )
    print("  peptides: {}".format(artifacts["peptides"]))
    print("  experimental: {} / {}".format(artifacts["hdx_exp"], artifacts["hdx_exp_dat"]))
    if artifacts["simulated"]:
        print("  simulated matrix: {}".format(artifacts["simulated"]))
    print("  true (noise-free) uptake: {}".format(artifacts["true_uptake"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())

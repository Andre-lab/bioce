"""
I/O helpers for HDX-MS and XL-MS inputs to multimodal Stan models.

File formats (same column layout as SAXS simulated matrices: rows = observations,
columns = conformers):

  HDX experimental (hdx_exp.dat):  uptake  sigma  [per flattened peptide×time obs]
  HDX simulated  (SimulatedHDX.txt): one row per observation, space-separated columns

  XL restraints (xl_restraints.dat):
      res_i  res_j  z  [d_max]  [tau]
    z = 1 observed crosslink, 0 absent / decoy; d_max and tau optional (defaults 30, 3 Å).

  XL distances (SimulatedXLdistances.txt): rows = crosslinks, cols = conformers (Cα or
  linker-compatible distance in Å).
"""
from __future__ import annotations

import numpy as np

DEFAULT_XL_DMAX = 30.0
DEFAULT_XL_TAU = 3.0


def read_matrix(path: str, dtype="float64") -> np.ndarray:
    return np.genfromtxt(path, dtype=dtype)


def prepare_saxs_likelihood_inputs(
    experimental: np.ndarray,
    simulated: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Rescale experimental and simulated SAXS so Stan's intensity ``scale`` is O(1).

    Each simulated column is divided by its max |I|; experimental I and σ are
    divided by max |I_exp|. Prevents ``pred → ±inf`` during HMC when calculator
    intensities span many orders of magnitude (pyausaxs / Pepsi / FoXS).
    """
    experimental = np.asarray(experimental, dtype=float).copy()
    simulated = np.asarray(simulated, dtype=float)
    if experimental.ndim != 2 or experimental.shape[1] < 3:
        raise ValueError("Experimental SAXS must have columns q, I, error")
    if simulated.ndim == 1:
        simulated = simulated.reshape(-1, 1)
    if simulated.ndim != 2:
        raise ValueError("Simulated SAXS must be a 2-D matrix")
    if simulated.shape[0] != experimental.shape[0]:
        raise ValueError(
            "SAXS q-point count mismatch: experimental {} vs simulated {}".format(
                experimental.shape[0], simulated.shape[0]
            )
        )
    if not np.all(np.isfinite(simulated)):
        raise RuntimeError("Simulated SAXS contains non-finite values")
    if not np.all(np.isfinite(experimental[:, 1:3])):
        raise RuntimeError("Experimental SAXS I/σ contains non-finite values")

    col_ref = np.max(np.abs(simulated), axis=0)
    if np.any(col_ref < 1e-300):
        raise RuntimeError(
            "Near-zero simulated SAXS columns {}; cannot normalize".format(
                np.where(col_ref < 1e-300)[0].tolist()
            )
        )
    simulated = simulated / col_ref

    i_ref = float(np.max(np.abs(experimental[:, 1])))
    if i_ref < 1e-300:
        raise RuntimeError("Experimental SAXS intensity is ~0; cannot normalize")
    experimental[:, 1] = experimental[:, 1] / i_ref
    experimental[:, 2] = experimental[:, 2] / i_ref
    # Keep errors usable for normal_lpdf (σ > 0).
    experimental[:, 2] = np.maximum(experimental[:, 2], 1e-12)
    return experimental, simulated


def read_hdx_experimental(path: str) -> tuple[np.ndarray, np.ndarray]:
    """Return (uptake, sigma) vectors."""
    data = read_matrix(path)
    if data.ndim == 1:
        if data.size % 2 != 0:
            raise ValueError("HDX experimental file must have uptake and sigma columns")
        data = data.reshape(-1, 2)
    if data.shape[1] < 2:
        raise ValueError("HDX experimental file needs at least two columns: uptake sigma")
    return data[:, 0], data[:, 1]


def read_xl_restraints(path: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Parse xl_restraints.dat.

    Returns (xl_obs, d_max, tau) as 1-D float/int arrays of length n_xl.
    """
    rows = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            rows.append(line.split())
    if not rows:
        raise ValueError("No crosslink restraints found in {}".format(path))

    xl_obs = []
    d_max = []
    tau = []
    for parts in rows:
        if len(parts) < 3:
            raise ValueError(
                "Each XL restraint line needs: res_i res_j z [d_max] [tau]: {}".format(
                    parts
                )
            )
        xl_obs.append(int(float(parts[2])))
        d_max.append(float(parts[3]) if len(parts) > 3 else DEFAULT_XL_DMAX)
        tau.append(float(parts[4]) if len(parts) > 4 else DEFAULT_XL_TAU)
    return (
        np.asarray(xl_obs, dtype=np.int32),
        np.asarray(d_max, dtype=np.float64),
        np.asarray(tau, dtype=np.float64),
    )


def check_sim_matrix(sim: np.ndarray, n_obs: int, label: str) -> int:
    """Ensure simulated matrix row count matches observations; return n_structures."""
    if sim.ndim != 2:
        raise ValueError("{} simulated matrix must be 2-D".format(label))
    if sim.shape[0] != n_obs:
        raise ValueError(
            "{} simulated rows ({}) != {} observations ({})".format(
                label, sim.shape[0], label, n_obs
            )
        )
    return sim.shape[1]

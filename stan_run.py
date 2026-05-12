"""
PyStan 3 (import stan) helpers mirroring PyStan 2 sampling defaults.

PyStan 2 used ``iter`` total iterations per chain with the first half as warmup
by default. CmdStan / PyStan 3 split ``num_warmup`` and ``num_samples`` explicitly.
"""
from __future__ import annotations

from typing import Any, Optional, Tuple


def iterations_to_warmup_and_samples(iterations: int) -> Tuple[int, int]:
    """Match PyStan 2 default split: ``warmup = iter // 2``, sampling = remainder."""
    iterations = int(iterations)
    num_warmup = max(1, iterations // 2)
    num_samples = max(1, iterations - num_warmup)
    return num_warmup, num_samples


def build_and_sample(
    model_code: str,
    data: dict,
    iterations: int,
    chains: int,
    njobs: Optional[int] = None,
    random_seed: Optional[int] = None,
    show_progress: bool = True,
) -> Any:
    """
    Compile with ``stan.build`` and draw posterior samples.

    Parameters
    ----------
    njobs
        Upper bound on parallel chains (passed as ``parallel_chains`` when supported).
    show_progress
        If False, attempts to silence progress output (CmdStan ``show_progress``).
    """
    import stan

    num_warmup, num_samples = iterations_to_warmup_and_samples(iterations)
    posterior = stan.build(
        model_code, data=data, random_seed=random_seed
    )
    kwargs: dict = {
        "num_chains": int(chains),
        "num_warmup": num_warmup,
        "num_samples": num_samples,
    }
    if njobs is not None and njobs > 0:
        kwargs["parallel_chains"] = min(int(chains), int(njobs))
    if not show_progress:
        kwargs["show_progress"] = False
    try:
        return posterior.sample(**kwargs)
    except TypeError:
        # Older CmdStan backends may not support all kwargs.
        kwargs.pop("parallel_chains", None)
        kwargs.pop("show_progress", None)
        return posterior.sample(**kwargs)


def plot_parameter_marginals(fit, par: str, filename: str, dpi: int = 300) -> None:
    """Histogram of each scalar component of ``par`` (similar spirit to PyStan 2 ``fit.plot``)."""
    import matplotlib.pyplot as plt
    import numpy as np

    arr = np.asarray(fit[par])
    if arr.ndim == 1:
        arr = arr.reshape(1, -1)
    n_par = arr.shape[0]
    ncols = min(5, max(1, n_par))
    nrows = (n_par + ncols - 1) // ncols
    fig, axes = plt.subplots(
        nrows,
        ncols,
        figsize=(3.2 * ncols, 2.4 * nrows),
        squeeze=False,
    )
    idx = 0
    for r in range(nrows):
        for c in range(ncols):
            ax = axes[r][c]
            if idx < n_par:
                ax.hist(arr[idx, :].ravel(), bins=40, density=True, color="steelblue")
                ax.set_title("{}[{}]".format(par, idx + 1) if n_par > 1 else par)
            else:
                ax.axis("off")
            idx += 1
    fig.subplots_adjust(wspace=0.35, hspace=0.45)
    fig.savefig(filename, dpi=dpi)
    plt.close(fig)

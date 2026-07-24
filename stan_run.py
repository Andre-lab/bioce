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
        When the backend supports it, may map to parallel chain execution; ignored if
        the installed httpstan rejects ``parallel_chains`` (falls back to defaults).
    show_progress
        When supported, passed to the sampler; ignored if the backend has no such field.
    """
    import stan

    num_warmup, num_samples = iterations_to_warmup_and_samples(iterations)
    try:
        posterior = stan.build(
            model_code, data=data, random_seed=random_seed
        )
    except ValueError as exc:
        # PyStan masks httpstan crashes (e.g. missing `stanc`) as a simdjson TAPE_ERROR.
        err = str(exc)
        if "TAPE_ERROR" in err or "improper structure" in err:
            raise RuntimeError(
                "Stan model build failed (httpstan returned a non-JSON error). "
                "Often this means the `stanc` binary is missing from httpstan — "
                "install pystan from pip (not conda-forge). "
                "Original error: {}".format(err)
            ) from exc
        raise
    base_kwargs = {
        "num_chains": int(chains),
        "num_warmup": num_warmup,
        "num_samples": num_samples,
    }
    optional = {}
    if njobs is not None and int(njobs) > 0:
        optional["parallel_chains"] = min(int(chains), int(njobs))
    if not show_progress:
        optional["show_progress"] = False

    kwargs = {**base_kwargs, **optional}
    try:
        return posterior.sample(**kwargs)
    except (TypeError, ValueError) as exc:
        err = str(exc).lower()
        # Newer httpstan / PyStan backends reject some CmdStan kwargs (ValueError) or
        # raise TypeError for unexpected keywords.
        if optional and (
            "unknown field" in err
            or "unexpected keyword" in err
            or "got an unexpected keyword" in err
        ):
            return posterior.sample(**base_kwargs)
        raise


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

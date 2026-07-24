"""
HDX-MS visualization helpers for bioce peptide×time experimental data.

Plots:
  - Uptake heatmap (peptide × time)
  - Kinetic curves (selected peptides)
  - Sequence map at a fixed labeling time
  - Observed vs predicted scatter (post-inference)
  - Residual map along sequence
  - Per-domain RMSE bar chart

Usage (CLI): plotHDX.py
Usage (library): load_hdx_dataset(...) then individual plot_* functions.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple, Union

import matplotlib.pyplot as plt
import numpy as np

from scilifelab_theme import AQUA, GRAPE, LIME, PALETTE, TEAL, apply_matplotlib_theme
from structure_observables import parse_hdx_experimental, parse_hdx_peptides

# nsp7–11 fusion domain boundaries (1-based inclusive); see docs/HDX_PXD033698_nsp7-11.md
NSP7_11_DOMAINS: Tuple[Tuple[str, int, int], ...] = (
    ("nsp7", 1, 83),
    ("nsp8", 84, 281),
    ("nsp9", 282, 386),
    ("nsp10", 387, 503),
    ("nsp11", 504, 516),
)


@dataclass
class HDXObservation:
    pep_idx: int
    time: float
    uptake: float
    sigma: float
    start: int
    end: int

    @property
    def midpoint(self) -> float:
        return 0.5 * (self.start + self.end)

    @property
    def label(self) -> str:
        return "{}–{}".format(self.start, self.end)


@dataclass
class HDXDataset:
    peptides: List[dict]
    observations: List[HDXObservation] = field(default_factory=list)
    predicted: Optional[np.ndarray] = None

    @property
    def times(self) -> List[float]:
        return sorted({obs.time for obs in self.observations})

    @property
    def n_peptides(self) -> int:
        return len(self.peptides)

    def observation_order(self) -> List[HDXObservation]:
        """Flattened order matching SimulatedHDX.txt rows (pep-major, time-minor)."""
        times = self.times
        if len(times) <= 1 and all(obs.time == 0.0 for obs in self.observations):
            by_pep = {obs.pep_idx: obs for obs in self.observations}
            return [by_pep[i] for i in range(self.n_peptides)]
        out: List[HDXObservation] = []
        by_key = {(o.pep_idx, o.time): o for o in self.observations}
        for pep_idx in range(self.n_peptides):
            for t in times:
                key = (pep_idx, t)
                if key in by_key:
                    out.append(by_key[key])
        return out

    def uptake_matrix(self) -> Tuple[np.ndarray, List[str], List[float]]:
        """Return (matrix, peptide_labels, times) with peptides sorted by start."""
        times = self.times
        pep_order = sorted(range(self.n_peptides), key=lambda i: self.peptides[i]["start"])
        labels = [
            "{} {}–{}".format(
                self.peptides[i]["chain"], self.peptides[i]["start"], self.peptides[i]["end"]
            )
            for i in pep_order
        ]
        by_key = {(o.pep_idx, o.time): o.uptake for o in self.observations}
        mat = np.full((len(pep_order), len(times)), np.nan)
        for row, pep_idx in enumerate(pep_order):
            for col, t in enumerate(times):
                mat[row, col] = by_key.get((pep_idx, t), np.nan)
        return mat, labels, times

    def attach_predictions(self, predicted: np.ndarray) -> None:
        ordered = self.observation_order()
        if predicted.size != len(ordered):
            raise ValueError(
                "predicted length {} != {} observations".format(predicted.size, len(ordered))
            )
        self.predicted = np.asarray(predicted, dtype=np.float64)


def _read_text_lines(source: Union[Path, Sequence[str]]) -> List[str]:
    if isinstance(source, Path):
        return source.read_text().splitlines()
    return list(source)


def load_hdx_dataset(
    peptides: Union[Path, Sequence[str]],
    experimental: Union[Path, Sequence[str]],
) -> HDXDataset:
    """Load peptides + experimental uptake from bioce file formats."""
    pep_lines = _read_text_lines(peptides)
    exp_lines = _read_text_lines(experimental)
    peptide_list = parse_hdx_peptides(pep_lines)
    uptake, sigma, pep_idx = parse_hdx_experimental(exp_lines, len(peptide_list))

    observations: List[HDXObservation] = []
    if pep_idx is None:
        for i in range(len(peptide_list)):
            observations.append(
                HDXObservation(
                    pep_idx=i,
                    time=0.0,
                    uptake=float(uptake[i]),
                    sigma=float(sigma[i]),
                    start=peptide_list[i]["start"],
                    end=peptide_list[i]["end"],
                )
            )
    else:
        rows = _parse_exp_rows(exp_lines)
        if rows and len(rows[0]) >= 4:
            for row in rows:
                pep_i = int(row[0])
                observations.append(
                    HDXObservation(
                        pep_idx=pep_i,
                        time=float(row[1]),
                        uptake=float(row[2]),
                        sigma=float(row[3]),
                        start=peptide_list[pep_i]["start"],
                        end=peptide_list[pep_i]["end"],
                    )
                )
        else:
            n_times = len(uptake) // len(peptide_list)
            times_list = _default_labeling_times(n_times)
            for i in range(len(uptake)):
                pep_i = int(pep_idx[i])
                t = times_list[i % n_times]
                observations.append(
                    HDXObservation(
                        pep_idx=pep_i,
                        time=float(t),
                        uptake=float(uptake[i]),
                        sigma=float(sigma[i]),
                        start=peptide_list[pep_i]["start"],
                        end=peptide_list[pep_i]["end"],
                    )
                )
    return HDXDataset(peptides=peptide_list, observations=observations)


def _parse_exp_rows(lines: Sequence[str]) -> List[List[float]]:
    rows = []
    for raw in lines:
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        rows.append([float(x) for x in line.split()])
    return rows


def _default_labeling_times(n_times: int) -> List[float]:
    """Labeling times for flattened 2-column exports (seconds)."""
    try:
        from simulateHDX import YADAV_LABELING_TIMES_SEC

        if n_times == len(YADAV_LABELING_TIMES_SEC):
            return list(YADAV_LABELING_TIMES_SEC)
    except ImportError:
        pass
    return [float(i) for i in range(n_times)]


def load_predictions_from_sim(
    dataset: HDXDataset,
    sim_hdx: Union[Path, np.ndarray],
    weights: Union[Path, Sequence[float], np.ndarray],
) -> np.ndarray:
    """Weighted ensemble prediction in flattened observation order."""
    sim = np.genfromtxt(sim_hdx) if isinstance(sim_hdx, Path) else np.asarray(sim_hdx)
    w = np.genfromtxt(weights) if isinstance(weights, Path) else np.asarray(weights, dtype=np.float64)
    if sim.ndim != 2:
        raise ValueError("sim_hdx must be 2-D")
    if w.size != sim.shape[1]:
        raise ValueError("weights length {} != {} structures".format(w.size, sim.shape[1]))
    ordered = dataset.observation_order()
    if sim.shape[0] != len(ordered):
        raise ValueError(
            "sim_hdx rows {} != {} observations".format(sim.shape[0], len(ordered))
        )
    pred = sim @ (w / w.sum())
    dataset.attach_predictions(pred)
    return pred


def domain_for_residue(
    residue: float,
    domains: Sequence[Tuple[str, int, int]] = NSP7_11_DOMAINS,
) -> str:
    r = int(round(residue))
    for name, start, end in domains:
        if start <= r <= end:
            return name
    return "other"


def _style_axes(ax: plt.Axes) -> None:
    ax.set_facecolor("#FAFCFA")
    ax.grid(axis="y", linestyle="--", alpha=0.4)


def plot_uptake_heatmap(
    dataset: HDXDataset,
    ax: Optional[plt.Axes] = None,
    cmap: str = "YlGnBu",
    vmin: Optional[float] = None,
    vmax: Optional[float] = None,
) -> plt.Figure:
    """Peptide × time heatmap of experimental uptake."""
    mat, labels, times = dataset.uptake_matrix()
    if ax is None:
        fig, ax = plt.subplots(figsize=(max(6, len(times) * 0.9), max(4, len(labels) * 0.12)))
    else:
        fig = ax.figure
    im = ax.imshow(
        mat,
        aspect="auto",
        cmap=cmap,
        vmin=vmin if vmin is not None else 0.0,
        vmax=vmax if vmax is not None else np.nanmax(mat) if np.any(np.isfinite(mat)) else 1.0,
        origin="upper",
    )
    ax.set_xticks(range(len(times)))
    ax.set_xticklabels(["{:.0g}".format(t) for t in times])
    ax.set_xlabel("Labeling time (s)")
    ax.set_yticks(range(len(labels)))
    step = max(1, len(labels) // 25)
    ax.set_yticks(range(0, len(labels), step))
    ax.set_yticklabels([labels[i] for i in range(0, len(labels), step)], fontsize=7)
    ax.set_ylabel("Peptide (chain start–end)")
    ax.set_title("HDX uptake heatmap")
    fig.colorbar(im, ax=ax, label="Fractional uptake", shrink=0.8)
    plt.tight_layout()
    return fig


def _pick_domain_representatives(dataset: HDXDataset, max_curves: int) -> List[int]:
    """One peptide per domain (midpoint nearest domain centre), then fill remaining slots."""
    domains = NSP7_11_DOMAINS
    chosen: List[int] = []
    by_domain: Dict[str, List[int]] = {d[0]: [] for d in domains}
    by_domain["other"] = []
    for i, pep in enumerate(dataset.peptides):
        mid = 0.5 * (pep["start"] + pep["end"])
        dom = domain_for_residue(mid)
        by_domain.setdefault(dom, []).append(i)

    for name, _start, end in domains:
        candidates = by_domain.get(name, [])
        if not candidates:
            continue
        centre = 0.5 * (_start + end)
        best = min(candidates, key=lambda i: abs(0.5 * (dataset.peptides[i]["start"] + dataset.peptides[i]["end"]) - centre))
        chosen.append(best)

    if len(chosen) < max_curves:
        remaining = [i for i in range(dataset.n_peptides) if i not in chosen]
        remaining.sort(key=lambda i: dataset.peptides[i]["start"])
        stride = max(1, len(remaining) // max(1, max_curves - len(chosen)))
        chosen.extend(remaining[::stride][: max_curves - len(chosen)])
    return chosen[:max_curves]


def plot_kinetic_curves(
    dataset: HDXDataset,
    peptide_indices: Optional[Sequence[int]] = None,
    max_curves: int = 12,
    ax: Optional[plt.Axes] = None,
    log_time: bool = True,
) -> plt.Figure:
    """Uptake vs labeling time for selected peptides (error bars from sigma)."""
    if peptide_indices is None:
        peptide_indices = _pick_domain_representatives(dataset, max_curves)
    if ax is None:
        fig, ax = plt.subplots(figsize=(7, 4.5))
    else:
        fig = ax.figure

    by_pep: Dict[int, List[HDXObservation]] = {}
    for obs in dataset.observations:
        by_pep.setdefault(obs.pep_idx, []).append(obs)

    for k, pep_idx in enumerate(peptide_indices):
        obs_list = sorted(by_pep.get(pep_idx, []), key=lambda o: o.time)
        if not obs_list:
            continue
        t = np.array([o.time for o in obs_list], dtype=float)
        y = np.array([o.uptake for o in obs_list])
        e = np.array([o.sigma for o in obs_list])
        color = PALETTE[k % len(PALETTE)]
        xplot = np.where(t > 0, t, 0.1) if log_time else t
        ax.errorbar(
            xplot, y, yerr=e, fmt="o-", ms=4, capsize=2,
            color=color, ecolor=AQUA, label=obs_list[0].label, alpha=0.9,
        )
    if log_time:
        ax.set_xscale("symlog", linthresh=1.0)
    ax.set_xlabel("Labeling time (s)")
    ax.set_ylabel("Fractional uptake")
    ax.set_title("Peptide uptake kinetics")
    ax.legend(fontsize=7, ncol=2, frameon=True)
    _style_axes(ax)
    plt.tight_layout()
    return fig


def plot_sequence_map(
    dataset: HDXDataset,
    time_sec: Optional[float] = None,
    domains: Sequence[Tuple[str, int, int]] = NSP7_11_DOMAINS,
    ax: Optional[plt.Axes] = None,
) -> plt.Figure:
    """Uptake along sequence at one labeling time (peptide midpoints)."""
    times = dataset.times
    if time_sec is None:
        time_sec = max(times) if times else 0.0
    obs_at_t = [o for o in dataset.observations if abs(o.time - time_sec) < 1e-6]
    if not obs_at_t:
        raise ValueError("No observations at time {} s".format(time_sec))

    if ax is None:
        fig, ax = plt.subplots(figsize=(10, 3.5))
    else:
        fig = ax.figure

    x = [o.midpoint for o in obs_at_t]
    y = [o.uptake for o in obs_at_t]
    e = [o.sigma for o in obs_at_t]
    widths = [max(2.0, o.end - o.start) for o in obs_at_t]

    ax.bar(
        x, y, width=widths, align="center",
        color=TEAL, edgecolor=AQUA, alpha=0.75, linewidth=0.5,
    )
    ax.errorbar(x, y, yerr=e, fmt="none", ecolor=GRAPE, capsize=1, alpha=0.6)

    ymax = max(y) if y else 1.0
    for name, start, end in domains:
        ax.axvspan(start, end, alpha=0.08, color=LIME, zorder=0)
        ax.text(
            0.5 * (start + end), ymax * 1.05, name,
            ha="center", va="bottom", fontsize=8, color=TEAL,
        )

    ax.set_xlabel("Residue (construct numbering)")
    ax.set_ylabel("Fractional uptake")
    ax.set_title("Sequence map at {:.0g} s".format(time_sec))
    ax.set_ylim(0, ymax * 1.15 if ymax > 0 else 1.0)
    _style_axes(ax)
    plt.tight_layout()
    return fig


def plot_observed_vs_predicted(
    dataset: HDXDataset,
    ax: Optional[plt.Axes] = None,
) -> plt.Figure:
    """Scatter of experimental uptake vs weighted model prediction."""
    if dataset.predicted is None:
        raise ValueError("Call load_predictions_from_sim() first")
    ordered = dataset.observation_order()
    obs = np.array([o.uptake for o in ordered])
    pred = dataset.predicted
    sig = np.array([o.sigma for o in ordered])
    times = np.array([o.time for o in ordered])

    if ax is None:
        fig, ax = plt.subplots(figsize=(5.5, 5.5))
    else:
        fig = ax.figure

    sc = ax.scatter(
        obs, pred, c=times, cmap="viridis", s=18, alpha=0.75,
        edgecolors="none", vmin=0, vmax=max(times) if times.size else 1,
    )
    lim = max(float(np.nanmax(obs)), float(np.nanmax(pred)), 0.05) * 1.05
    ax.plot([0, lim], [0, lim], "--", color=GRAPE, lw=1, label="1:1")
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_xlabel("Observed uptake")
    ax.set_ylabel("Predicted uptake")
    ax.set_title("Observed vs predicted")
    ax.legend(frameon=True)
    fig.colorbar(sc, ax=ax, label="Time (s)", shrink=0.8)
    _style_axes(ax)
    plt.tight_layout()
    return fig


def plot_residual_map(
    dataset: HDXDataset,
    time_sec: Optional[float] = None,
    domains: Sequence[Tuple[str, int, int]] = NSP7_11_DOMAINS,
    ax: Optional[plt.Axes] = None,
) -> plt.Figure:
    """Residual (observed − predicted) along sequence at one time."""
    if dataset.predicted is None:
        raise ValueError("Call load_predictions_from_sim() first")
    ordered = dataset.observation_order()
    pred_by_key = {
        (o.pep_idx, o.time): dataset.predicted[i]
        for i, o in enumerate(ordered)
    }
    times = dataset.times
    if time_sec is None:
        time_sec = max(times) if times else 0.0

    obs_at_t = [o for o in dataset.observations if abs(o.time - time_sec) < 1e-6]
    if not obs_at_t:
        raise ValueError("No observations at time {} s".format(time_sec))

    if ax is None:
        fig, ax = plt.subplots(figsize=(10, 3.5))
    else:
        fig = ax.figure

    x, res = [], []
    for o in obs_at_t:
        pred = pred_by_key.get((o.pep_idx, o.time), np.nan)
        x.append(o.midpoint)
        res.append(o.uptake - pred)

    colors = [TEAL if r >= 0 else GRAPE for r in res]
    ax.bar(x, res, width=6, color=colors, alpha=0.7, edgecolor="none")
    ax.axhline(0, color=GRAPE, lw=0.8)

    for name, start, end in domains:
        ax.axvspan(start, end, alpha=0.06, color=LIME, zorder=0)

    ax.set_xlabel("Residue (construct numbering)")
    ax.set_ylabel("Residual (obs − pred)")
    ax.set_title("Residual map at {:.0g} s".format(time_sec))
    _style_axes(ax)
    plt.tight_layout()
    return fig


def per_domain_rmse(
    dataset: HDXDataset,
    domains: Sequence[Tuple[str, int, int]] = NSP7_11_DOMAINS,
) -> Dict[str, float]:
    """RMSE grouped by peptide midpoint domain."""
    if dataset.predicted is None:
        raise ValueError("Call load_predictions_from_sim() first")
    ordered = dataset.observation_order()
    by_domain: Dict[str, List[float]] = {d[0]: [] for d in domains}
    by_domain["other"] = []
    for i, obs in enumerate(ordered):
        resid = (obs.uptake - dataset.predicted[i]) ** 2
        dom = domain_for_residue(obs.midpoint, domains)
        by_domain.setdefault(dom, []).append(resid)
    return {
        dom: float(np.sqrt(np.mean(sq))) if sq else np.nan
        for dom, sq in by_domain.items()
        if sq
    }


def plot_domain_rmse(
    dataset: HDXDataset,
    domains: Sequence[Tuple[str, int, int]] = NSP7_11_DOMAINS,
    ax: Optional[plt.Axes] = None,
) -> plt.Figure:
    """Bar chart of RMSE per domain."""
    rmse = per_domain_rmse(dataset, domains)
    labels = [d[0] for d in domains if d[0] in rmse]
    if "other" in rmse and not np.isnan(rmse["other"]):
        labels.append("other")
    values = [rmse[l] for l in labels]

    if ax is None:
        fig, ax = plt.subplots(figsize=(6, 3.5))
    else:
        fig = ax.figure

    colors = [TEAL if v == min(values) else LIME for v in values]
    ax.bar(labels, values, color=colors, edgecolor=TEAL, linewidth=0.6)
    ax.set_ylabel("RMSE")
    ax.set_title("HDX fit error by domain")
    _style_axes(ax)
    plt.tight_layout()
    return fig


def save_all_hdx_plots(
    dataset: HDXDataset,
    out_dir: Path,
    dpi: int = 150,
    include_model_plots: bool = True,
) -> Dict[str, Path]:
    """Write standard HDX figures to out_dir; return path map."""
    apply_matplotlib_theme()
    out_dir.mkdir(parents=True, exist_ok=True)
    paths: Dict[str, Path] = {}

    fig = plot_uptake_heatmap(dataset)
    p = out_dir / "hdx_heatmap.png"
    fig.savefig(p, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    paths["heatmap"] = p

    fig = plot_kinetic_curves(dataset)
    p = out_dir / "hdx_kinetics.png"
    fig.savefig(p, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    paths["kinetics"] = p

    if len(dataset.times) >= 1:
        fig = plot_sequence_map(dataset)
        p = out_dir / "hdx_sequence_map.png"
        fig.savefig(p, dpi=dpi, bbox_inches="tight")
        plt.close(fig)
        paths["sequence_map"] = p

    if include_model_plots and dataset.predicted is not None:
        fig = plot_observed_vs_predicted(dataset)
        p = out_dir / "hdx_obs_vs_pred.png"
        fig.savefig(p, dpi=dpi, bbox_inches="tight")
        plt.close(fig)
        paths["obs_vs_pred"] = p

        fig = plot_residual_map(dataset)
        p = out_dir / "hdx_residual_map.png"
        fig.savefig(p, dpi=dpi, bbox_inches="tight")
        plt.close(fig)
        paths["residual_map"] = p

        fig = plot_domain_rmse(dataset)
        p = out_dir / "hdx_domain_rmse.png"
        fig.savefig(p, dpi=dpi, bbox_inches="tight")
        plt.close(fig)
        paths["domain_rmse"] = p

    return paths

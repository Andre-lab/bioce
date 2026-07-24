#!/usr/bin/env python3
"""
Convert HDXer calc_hdx segment-fraction outputs to bioce SimulatedHDX.txt.

Also provides helpers to build HDXer segfile / experimental files from bioce
HDX inputs (hdx_peptides.txt, hdx_exp.txt).

Usage:
  # Per-structure fraction files → SimulatedHDX matrix
  python convertHDXer.py hdxer_out/ --peptides hdx_peptides.txt \\
      --exp hdx_exp.txt -o SimulatedHDX.txt

  # Build HDXer segfile from bioce peptide list
  python convertHDXer.py --write-segfile hdx_peptides.txt -o segfile.txt

  # Build HDXer experimental file (for calc_hdx -exp)
  python convertHDXer.py --write-exp-hdxer hdx_peptides.txt hdx_exp.txt -o expt_dfracs.dat

See docs/HDX_PXD033698_nsp7-11.md and runHDXerEnsemble.py.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

HDXER_SUMMARY_SUFFIX = "SUMMARY_segment_average_fractions.dat"
HDXER_SUMMARY_GLOB = "*{}".format(HDXER_SUMMARY_SUFFIX)


def parse_peptides_file(path: Path) -> List[dict]:
    peptides = []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 3:
            continue
        peptides.append({
            "chain": parts[0],
            "start": int(parts[1]),
            "end": int(parts[2]),
        })
    if not peptides:
        raise ValueError("No peptides in {}".format(path))
    return peptides


def parse_exp_observations(
    exp_path: Path, peptides: Sequence[dict]
) -> List[dict]:
    """Return observations sorted pep_idx major, time minor."""
    rows = []
    two_column = True
    for raw in exp_path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        vals = [float(x) for x in line.split()]
        if len(vals) == 2:
            rows.append({"pep_idx": len(rows), "time": 0.0, "uptake": vals[0], "sigma": vals[1]})
        elif len(vals) >= 4:
            two_column = False
            rows.append({
                "pep_idx": int(vals[0]),
                "time": vals[1],
                "uptake": vals[2],
                "sigma": vals[3],
            })
        else:
            raise ValueError("Bad HDX exp line: {}".format(line))
    if not rows:
        raise ValueError("No experimental observations in {}".format(exp_path))
    if two_column and len(rows) == len(peptides):
        return [
            {
                "pep_idx": i,
                "time": 0.0,
                "start": peptides[i]["start"],
                "end": peptides[i]["end"],
                "uptake": rows[i]["uptake"],
                "sigma": rows[i]["sigma"],
            }
            for i in range(len(peptides))
        ]
    obs = []
    for row in rows:
        idx = int(row["pep_idx"])
        if idx < 0 or idx >= len(peptides):
            raise ValueError("pep_idx {} out of range (n={})".format(idx, len(peptides)))
        obs.append({
            "pep_idx": idx,
            "time": row["time"],
            "start": peptides[idx]["start"],
            "end": peptides[idx]["end"],
            "uptake": row.get("uptake"),
            "sigma": row.get("sigma"),
        })
    return sorted(obs, key=lambda o: (o["pep_idx"], o["time"]))


def parse_hdxer_fractions(path: Path) -> Tuple[List[float], List[Tuple[int, int, List[float]]]]:
    """
    Parse HDXer *SUMMARY_segment_average_fractions.dat.

    Returns (times_minutes, [(start, end, fractions), ...]).
    """
    times: List[float] = []
    segments: List[Tuple[int, int, List[float]]] = []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#"):
            m = re.search(r"Times\s*/\s*min:\s*(.+)$", line, re.I)
            if m:
                times = [float(x) for x in m.group(1).split()]
            continue
        parts = line.split()
        if len(parts) < 3:
            continue
        start, end = int(parts[0]), int(parts[1])
        fracs = [float(x) for x in parts[2:]]
        segments.append((start, end, fracs))
    if not segments:
        raise ValueError("No segment rows in {}".format(path))
    if not times:
        n_t = len(segments[0][2])
        times = list(range(n_t))
    return times, segments


def _time_index(
    time_sec: float,
    times_min: Sequence[float],
    exp_time_unit: str,
    tol: float,
) -> int:
    if exp_time_unit == "seconds":
        target = time_sec / 60.0
    elif exp_time_unit == "minutes":
        target = time_sec
    else:
        raise ValueError("exp_time_unit must be 'seconds' or 'minutes'")
    best_i = 0
    best_d = abs(times_min[0] - target)
    for i, t in enumerate(times_min):
        d = abs(t - target)
        if d < best_d:
            best_d = d
            best_i = i
    if best_d > tol:
        raise ValueError(
            "No HDXer time column matches {:.4g} {} (nearest {:.4g} min, delta {:.4g})".format(
                time_sec, exp_time_unit, times_min[best_i], best_d
            )
        )
    return best_i


def build_segment_lookup(
    segments: Sequence[Tuple[int, int, List[float]]],
) -> Dict[Tuple[int, int], List[float]]:
    lookup: Dict[Tuple[int, int], List[float]] = {}
    for start, end, fracs in segments:
        key = (start, end)
        if key in lookup:
            raise ValueError("Duplicate segment {}-{} in HDXer output".format(start, end))
        lookup[key] = fracs
    return lookup


def collect_fraction_files(
    inputs: Sequence[Path],
    glob_pattern: str = HDXER_SUMMARY_GLOB,
) -> List[Path]:
    files: List[Path] = []
    for item in inputs:
        if item.is_file():
            files.append(item)
        elif item.is_dir():
            files.extend(sorted(item.glob(glob_pattern)))
        else:
            raise FileNotFoundError(item)
    if not files:
        raise ValueError(
            "No HDXer fraction files found (expected *{})".format(HDXER_SUMMARY_SUFFIX)
        )
    return files


def build_simulated_matrix(
    fraction_files: Sequence[Path],
    observations: Sequence[dict],
    exp_time_unit: str = "seconds",
    time_tol_min: float = 0.02,
) -> Tuple[np.ndarray, List[str]]:
    """
    Rows = observations (pep×time order), columns = structures.
    Returns (matrix, structure_labels).
    """
    n_obs = len(observations)
    n_struct = len(fraction_files)
    sim = np.full((n_obs, n_struct), np.nan)
    labels = []

    ref_times: Optional[List[float]] = None
    ref_lookup: Optional[Dict[Tuple[int, int], List[float]]] = None

    for j, fpath in enumerate(fraction_files):
        labels.append(fpath.name.replace(HDXER_SUMMARY_SUFFIX, ""))
        times_min, segments = parse_hdxer_fractions(fpath)
        lookup = build_segment_lookup(segments)
        if ref_times is None:
            ref_times = times_min
            ref_lookup = lookup
        elif times_min != ref_times:
            raise ValueError(
                "Time columns differ in {} vs first structure".format(fpath)
            )
        for i, obs in enumerate(observations):
            key = (obs["start"], obs["end"])
            if key not in lookup:
                raise ValueError(
                    "Segment {}-{} missing in {} (check numbering vs hdx_peptides.txt)".format(
                        key[0], key[1], fpath
                    )
                )
            t_idx = _time_index(
                obs["time"], times_min, exp_time_unit, time_tol_min
            )
            sim[i, j] = lookup[key][t_idx]

    if np.any(np.isnan(sim)):
        raise ValueError("Simulated matrix contains NaN (unmatched observations)")
    return sim, labels


def write_simulated_matrix(sim: np.ndarray, path: Path) -> None:
    np.savetxt(path, sim, fmt="%.8g")


def write_segfile(peptides: Sequence[dict], path: Path) -> None:
    """HDXer segfile: start end per line (1-based inclusive)."""
    with open(path, "w") as handle:
        for pep in peptides:
            handle.write("{} {}\n".format(pep["start"], pep["end"]))


def observations_to_times_min(
    observations: Sequence[dict], exp_time_unit: str
) -> List[float]:
    times_sec = sorted({obs["time"] for obs in observations})
    if exp_time_unit == "seconds":
        return [t / 60.0 for t in times_sec]
    if exp_time_unit == "minutes":
        return list(times_sec)
    raise ValueError("exp_time_unit must be 'seconds' or 'minutes'")


def write_hdxer_expfile(
    peptides: Sequence[dict],
    observations: Sequence[dict],
    path: Path,
    exp_time_unit: str = "seconds",
) -> None:
    """HDXer -exp format: start end frac1 frac2 ... with times in header (minutes)."""
    times_min = observations_to_times_min(observations, exp_time_unit)
    by_pep_time: Dict[Tuple[int, float], float] = {}
    for obs in observations:
        by_pep_time[(obs["pep_idx"], obs["time"])] = obs["uptake"]

    times_sec = sorted({obs["time"] for obs in observations})
    with open(path, "w") as handle:
        handle.write(
            "# ResStr ResEnd Deuterated fractions, Times / min: {}\n".format(
                " ".join("{:.6g}".format(t) for t in times_min)
            )
        )
        for idx, pep in enumerate(peptides):
            fracs = []
            for t in times_sec:
                val = by_pep_time.get((idx, t))
                if val is None:
                    raise ValueError(
                        "Missing uptake for peptide {} at time {}".format(idx, t)
                    )
                fracs.append(val)
            handle.write(
                "{} {} {}\n".format(
                    pep["start"],
                    pep["end"],
                    " ".join("{:.6f}".format(f) for f in fracs),
                )
            )


def write_per_structure_files(
    sim: np.ndarray,
    labels: Sequence[str],
    out_dir: Path,
    suffix: str = ".hdx",
) -> None:
    """One uptake column per structure for prepareHDX.py."""
    out_dir.mkdir(parents=True, exist_ok=True)
    for j, label in enumerate(labels):
        col = sim[:, j]
        out_path = out_dir / "{}{}".format(label, suffix)
        np.savetxt(out_path, col, fmt="%.8g")


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Convert HDXer calc_hdx outputs to bioce SimulatedHDX.txt."
    )
    parser.add_argument(
        "inputs",
        nargs="*",
        help="HDXer *SUMMARY_segment_average_fractions.dat files or directories",
    )
    parser.add_argument(
        "--peptides",
        type=Path,
        help="bioce hdx_peptides.txt (defines segment order)",
    )
    parser.add_argument(
        "--exp",
        type=Path,
        help="bioce hdx_exp.txt or hdx_exp.dat (defines observation order)",
    )
    parser.add_argument(
        "-o", "--output",
        type=Path,
        default=Path("SimulatedHDX.txt"),
        help="Output SimulatedHDX.txt path [default: SimulatedHDX.txt]",
    )
    parser.add_argument(
        "--exp-time-unit",
        choices=("seconds", "minutes"),
        default="seconds",
        help="Time unit in --exp file [default: seconds]",
    )
    parser.add_argument(
        "--time-tol-min",
        type=float,
        default=0.02,
        help="Max |Δt| (minutes) when matching exp times to HDXer columns [default: 0.02]",
    )
    parser.add_argument(
        "--per-structure-dir",
        type=Path,
        default=None,
        help="Also write one .hdx file per structure (for prepareHDX.py)",
    )
    parser.add_argument(
        "--write-segfile",
        type=Path,
        metavar="PEPTIDES",
        help="Write HDXer segfile from bioce hdx_peptides.txt; -o is output segfile",
    )
    parser.add_argument(
        "--write-exp-hdxer",
        nargs=2,
        metavar=("PEPTIDES", "EXP"),
        help="Write HDXer experimental dfracs file from bioce inputs",
    )
    args = parser.parse_args(argv)

    if args.write_segfile:
        peptides = parse_peptides_file(args.write_segfile)
        write_segfile(peptides, args.output)
        print("Wrote HDXer segfile ({} segments): {}".format(len(peptides), args.output))
        return 0

    if args.write_exp_hdxer:
        pep_path = Path(args.write_exp_hdxer[0])
        exp_path = Path(args.write_exp_hdxer[1])
        peptides = parse_peptides_file(pep_path)
        observations = parse_exp_observations(exp_path, peptides)
        write_hdxer_expfile(peptides, observations, args.output, args.exp_time_unit)
        print("Wrote HDXer experimental file: {}".format(args.output))
        return 0

    if not args.inputs:
        parser.error("Provide fraction file(s)/dir(s), or use --write-segfile / --write-exp-hdxer")
    if not args.peptides or not args.exp:
        parser.error("--peptides and --exp are required for matrix conversion")

    peptides = parse_peptides_file(args.peptides)
    observations = parse_exp_observations(args.exp, peptides)
    fraction_files = collect_fraction_files([Path(p) for p in args.inputs])
    sim, labels = build_simulated_matrix(
        fraction_files,
        observations,
        exp_time_unit=args.exp_time_unit,
        time_tol_min=args.time_tol_min,
    )
    write_simulated_matrix(sim, args.output)
    print(
        "Wrote {} ({} observations × {} structures)".format(
            args.output, sim.shape[0], sim.shape[1]
        )
    )
    if args.per_structure_dir:
        write_per_structure_files(sim, labels, args.per_structure_dir)
        print("  per-structure files in {}".format(args.per_structure_dir))
    return 0


if __name__ == "__main__":
    sys.exit(main())

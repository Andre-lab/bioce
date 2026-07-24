#!/usr/bin/env python3
"""
Convert HDX Workbench exported tables to bioce HDX input files.

Usage:
  python convertHDXWorkbench.py export.csv --chain A --scale 0.01 -o out_dir/
  python convertHDXWorkbench.py export.csv --chain A --time 3600 -o out_dir/

See docs/HDX_PXD033698_nsp7-11.md for PXD033698 / nsp7-11 workflow.
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

# Aliases for common HDX Workbench / vendor export headers (case-insensitive).
COL_START = ("start", "start position", "startposition", "start_res", "startpos")
COL_END = ("end", "end position", "endposition", "end_res", "endpos")
COL_TIME = (
    "exposure",
    "exposure time",
    "exposuretime",
    "deut time (sec)",
    "deut time",
    "time",
    "time (sec)",
    "timepoint",
)
COL_UPTAKE = (
    "%d",
    "percent d",
    "deuterium uptake",
    "uptake",
    "d",
    "d_inc",
    "fraction d",
)
COL_SIGMA = (
    "std dev",
    "stddev",
    "standard deviation",
    "sd",
    "error",
    "se",
    "sigma",
)
COL_STATE = ("state", "sample", "protein state", "condition", "experiment")
COL_SEQUENCE = ("sequence", "seq", "peptide")


def _norm(name: str) -> str:
    return re.sub(r"[\s_]+", " ", name.strip().lower())


def _pick_column(fieldnames: Sequence[str], aliases: Iterable[str]) -> Optional[str]:
    normalized = {_norm(f): f for f in fieldnames}
    for alias in aliases:
        key = _norm(alias)
        if key in normalized:
            return normalized[key]
    return None


def _parse_float(value: str) -> Optional[float]:
    value = (value or "").strip()
    if not value or value.lower() in ("na", "nan", "none", "-"):
        return None
    try:
        return float(value)
    except ValueError:
        return None


def _parse_time(value: str) -> Optional[float]:
    value = (value or "").strip()
    if not value:
        return None
    # Accept "3600", "3600s", "60 min" (converted to seconds).
    m = re.match(r"^([\d.]+)\s*(s|sec|secs|second|seconds)?$", value, re.I)
    if m:
        return float(m.group(1))
    m = re.match(r"^([\d.]+)\s*(m|min|mins|minute|minutes)$", value, re.I)
    if m:
        return float(m.group(1)) * 60.0
    m = re.match(r"^([\d.]+)\s*(h|hr|hrs|hour|hours)$", value, re.I)
    if m:
        return float(m.group(1)) * 3600.0
    try:
        return float(value)
    except ValueError:
        return None


def read_workbench_table(path: Path) -> Tuple[List[str], List[dict]]:
    with open(path, newline="", encoding="utf-8-sig") as handle:
        sample = handle.read(4096)
        handle.seek(0)
        delimiter = "\t" if sample.count("\t") > sample.count(",") else ","
        reader = csv.DictReader(handle, delimiter=delimiter)
        if not reader.fieldnames:
            raise ValueError("No header row found in {}".format(path))
        rows = list(reader)
    return list(reader.fieldnames), rows


def load_records(
    path: Path,
    chain: str,
    state_filter: Optional[str],
    scale: float,
    offset: int,
    default_sigma_frac: float,
) -> Tuple[List[dict], List[dict]]:
    """
    Return (unique_peptides, observations).

    peptides: {start, end, chain}
    observations: {pep_key, time, uptake, sigma}
    """
    fieldnames, rows = read_workbench_table(path)
    col_start = _pick_column(fieldnames, COL_START)
    col_end = _pick_column(fieldnames, COL_END)
    col_time = _pick_column(fieldnames, COL_TIME)
    col_uptake = _pick_column(fieldnames, COL_UPTAKE)
    col_sigma = _pick_column(fieldnames, COL_SIGMA)
    col_state = _pick_column(fieldnames, COL_STATE)

    if not col_start or not col_end:
        raise ValueError(
            "Could not find Start/End columns in {}. Headers: {}".format(
                path, ", ".join(fieldnames)
            )
        )
    if not col_uptake:
        raise ValueError(
            "Could not find uptake column (%D / Uptake) in {}.".format(path)
        )

    state_re = re.compile(state_filter, re.I) if state_filter else None
    peptide_order: List[Tuple[int, int]] = []
    peptide_index: Dict[Tuple[int, int], int] = {}
    observations: List[dict] = []

    for row in rows:
        if col_state and state_re:
            state_val = row.get(col_state, "")
            if not state_re.search(state_val or ""):
                continue

        start = int(float(row[col_start])) + offset
        end = int(float(row[col_end])) + offset
        if start > end:
            start, end = end, start
        key = (start, end)
        if key not in peptide_index:
            peptide_index[key] = len(peptide_order)
            peptide_order.append(key)

        uptake_raw = _parse_float(row.get(col_uptake, ""))
        if uptake_raw is None:
            continue
        uptake = uptake_raw * scale

        sigma = None
        if col_sigma:
            sigma = _parse_float(row.get(col_sigma, ""))
            if sigma is not None:
                sigma = sigma * scale
        if sigma is None or sigma <= 0:
            sigma = max(0.01 * scale * 100, default_sigma_frac * max(uptake, 1e-6))

        time_val = 0.0
        if col_time:
            parsed = _parse_time(str(row.get(col_time, "")))
            if parsed is not None:
                time_val = parsed
        elif col_state:
            # Infer time from state name, e.g. nsp7-11_Apo_3600 or ..._t0
            state_name = str(row.get(col_state, ""))
            m = re.search(r"(?:^|[_\s-])(t0|0s|0)(?:[_\s-]|$)", state_name, re.I)
            if m:
                time_val = 0.0
            else:
                m = re.search(r"(?:^|[_\s-])(\d+)(?:[_\s-]|$)", state_name)
                if m:
                    time_val = float(m.group(1))

        observations.append({
            "pep_idx": peptide_index[key],
            "start": start,
            "end": end,
            "time": time_val,
            "uptake": uptake,
            "sigma": sigma,
        })

    if not peptide_order:
        raise ValueError("No peptides parsed from {} (check --state-filter).".format(path))

    peptides = [
        {"chain": chain, "start": s, "end": e}
        for s, e in peptide_order
    ]
    return peptides, observations


def write_peptides(peptides: List[dict], path: Path) -> None:
    with open(path, "w") as handle:
        handle.write("# chain start end\n")
        for pep in peptides:
            handle.write("{} {} {}\n".format(pep["chain"], pep["start"], pep["end"]))


def write_exp_two_column(
    observations: List[dict], path: Path, time: Optional[float]
) -> None:
    """One row per peptide at a single time (uptake sigma)."""
    if time is None:
        times = sorted({obs["time"] for obs in observations})
        if len(times) != 1:
            raise ValueError(
                "Multiple exposure times present; use --time or write 4-column format."
            )
        time = times[0]
    by_pep: Dict[int, dict] = {}
    for obs in observations:
        if abs(obs["time"] - time) > 1e-6:
            continue
        by_pep[obs["pep_idx"]] = obs
    if not by_pep:
        raise ValueError("No observations at time {} s.".format(time))
    n_pep = max(by_pep) + 1
    with open(path, "w") as handle:
        for idx in range(n_pep):
            if idx not in by_pep:
                raise ValueError("Missing peptide index {} at time {} s.".format(idx, time))
            obs = by_pep[idx]
            handle.write("{:.6f} {:.6f}\n".format(obs["uptake"], obs["sigma"]))


def write_exp_time_series(observations: List[dict], path: Path) -> None:
    """pep_idx time uptake sigma (pep_idx 0-based)."""
    rows = sorted(observations, key=lambda o: (o["pep_idx"], o["time"]))
    with open(path, "w") as handle:
        handle.write("# pep_idx time uptake sigma\n")
        for obs in rows:
            handle.write(
                "{} {:.6f} {:.6f} {:.6f}\n".format(
                    obs["pep_idx"], obs["time"], obs["uptake"], obs["sigma"]
                )
            )


def write_exp_flat_cli(observations: List[dict], path: Path) -> None:
    """Flattened uptake sigma for CLI (row order = pep_idx major, time minor)."""
    rows = sorted(observations, key=lambda o: (o["pep_idx"], o["time"]))
    with open(path, "w") as handle:
        for obs in rows:
            handle.write("{:.6f} {:.6f}\n".format(obs["uptake"], obs["sigma"]))


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Convert HDX Workbench CSV/TSV export to bioce HDX files."
    )
    parser.add_argument("export_file", help="HDX Workbench exported table (CSV or TSV)")
    parser.add_argument(
        "-o", "--output-dir", default=".", help="Output directory [default: .]"
    )
    parser.add_argument(
        "--chain", default="A", help="PDB chain id for all peptides [default: A]"
    )
    parser.add_argument(
        "--state-filter",
        default=None,
        help="Regex on State/Sample column (e.g. 'Apo' or 'nsp7-11_Apo')",
    )
    parser.add_argument(
        "--scale",
        type=float,
        default=0.01,
        help="Multiply uptake/sigma (0.01 if Workbench %%D is 0-100) [default: 0.01]",
    )
    parser.add_argument(
        "--offset",
        type=int,
        default=0,
        help="Add to Start/End for PDB auth_seq_id offset [default: 0]",
    )
    parser.add_argument(
        "--default-sigma-frac",
        type=float,
        default=0.1,
        help="Fallback sigma = frac * uptake when SD missing [default: 0.1]",
    )
    parser.add_argument(
        "--time",
        type=float,
        default=None,
        help="Single time point (seconds) for hdx_exp_single_time.txt "
        "(default: 3600 if present, else only time point)",
    )
    parser.add_argument(
        "--list-columns",
        action="store_true",
        help="Print detected column mapping and exit",
    )
    args = parser.parse_args(argv)

    export_path = Path(args.export_file)
    if not export_path.is_file():
        print("File not found: {}".format(export_path), file=sys.stderr)
        return 1

    fieldnames, _ = read_workbench_table(export_path)
    mapping = {
        "start": _pick_column(fieldnames, COL_START),
        "end": _pick_column(fieldnames, COL_END),
        "time": _pick_column(fieldnames, COL_TIME),
        "uptake": _pick_column(fieldnames, COL_UPTAKE),
        "sigma": _pick_column(fieldnames, COL_SIGMA),
        "state": _pick_column(fieldnames, COL_STATE),
    }
    if args.list_columns:
        print("Detected columns in {}:".format(export_path))
        for key, val in mapping.items():
            print("  {} -> {}".format(key, val or "(not found)"))
        print("All headers:", ", ".join(fieldnames))
        return 0

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    peptides, observations = load_records(
        export_path,
        chain=args.chain,
        state_filter=args.state_filter,
        scale=args.scale,
        offset=args.offset,
        default_sigma_frac=args.default_sigma_frac,
    )

    times = sorted({obs["time"] for obs in observations})
    pep_path = out_dir / "hdx_peptides.txt"
    ts_path = out_dir / "hdx_exp.txt"
    single_path = out_dir / "hdx_exp_single_time.txt"
    cli_path = out_dir / "hdx_exp.dat"

    write_peptides(peptides, pep_path)

    if len(times) > 1:
        write_exp_time_series(observations, ts_path)
        write_exp_flat_cli(observations, cli_path)
        pick_time = args.time
        if pick_time is None:
            pick_time = 3600.0 if 3600.0 in times else times[-1]
        write_exp_two_column(observations, single_path, pick_time)
    else:
        write_exp_two_column(observations, ts_path, times[0] if times else 0.0)
        write_exp_two_column(observations, single_path, times[0] if times else 0.0)
        write_exp_two_column(observations, cli_path, times[0] if times else 0.0)

    print("Wrote {} peptides, {} observations, times: {}".format(
        len(peptides), len(observations), times
    ))
    print("  {}".format(pep_path))
    print("  {}".format(ts_path))
    print("  {} (single time)".format(single_path))
    if len(times) > 1:
        print("  {} (CLI flattened uptake sigma)".format(cli_path))
    return 0


if __name__ == "__main__":
    sys.exit(main())

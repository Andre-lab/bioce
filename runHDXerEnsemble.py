#!/usr/bin/env python3
"""
Run HDXer calc_hdx on each PDB in an ensemble and build bioce SimulatedHDX.txt.

Requires a local HDXer install (https://github.com/Lucy-Forrest-Lab/HDXer).
Set HDXER_PATH or put calc_hdx.py on PATH.

Usage:
  python runHDXerEnsemble.py pdb_dir/ \\
      --peptides serve/examples/nsp7-11_hdx/hdx_peptides.txt \\
      --exp serve/examples/nsp7-11_hdx/hdx_exp.txt \\
      -o hdxer_calc/ --simulated SimulatedHDX.txt

See docs/HDX_PXD033698_nsp7-11.md.
"""
from __future__ import annotations

import argparse
import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path
from typing import List, Optional

from convertHDXer import (
    HDXER_SUMMARY_SUFFIX,
    build_simulated_matrix,
    observations_to_times_min,
    parse_exp_observations,
    parse_peptides_file,
    write_hdxer_expfile,
    write_segfile,
    write_simulated_matrix,
)


def find_calc_hdx() -> Path:
    env = os.environ.get("HDXER_PATH")
    if env:
        candidate = Path(env) / "HDXer" / "calc_hdx.py"
        if candidate.is_file():
            return candidate
    which = shutil.which("calc_hdx.py")
    if which:
        return Path(which)
    raise RuntimeError(
        "calc_hdx.py not found. Clone HDXer, set HDXER_PATH, and install HDXER_ENV "
        "(see https://github.com/Lucy-Forrest-Lab/HDXer)."
    )


def list_pdbs(pdb_dir: Path) -> List[Path]:
    paths = sorted(pdb_dir.glob("*.pdb")) + sorted(pdb_dir.glob("*.PDB"))
    seen = set()
    unique = []
    for p in paths:
        key = str(p.resolve())
        if key not in seen:
            seen.add(key)
            unique.append(p)
    if not unique:
        raise ValueError("No PDB files in {}".format(pdb_dir))
    return unique


def run_calc_hdx(
    calc_hdx: Path,
    pdb_path: Path,
    segfile: Path,
    expfile: Optional[Path],
    times_min: List[float],
    out_dir: Path,
    prefix: str,
    method: str,
    python_exe: str,
    dry_run: bool,
) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    dt_args = [str(t) for t in times_min]
    cmd = [
        python_exe,
        str(calc_hdx),
        "-t", str(pdb_path),
        "-p", str(pdb_path),
        "-m", method,
        "-seg", str(segfile),
        "-out", prefix,
        "-dt",
    ] + dt_args
    if expfile is not None:
        cmd.extend(["-exp", str(expfile)])
    log_path = out_dir / "{}calc_hdx.log".format(prefix)
    cmd.extend(["-log", str(log_path)])

    if dry_run:
        print(" ".join(shlex.quote(c) for c in cmd))
        return out_dir / "{}{}".format(prefix, HDXER_SUMMARY_SUFFIX)

    proc = subprocess.run(
        cmd,
        cwd=str(out_dir),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    if proc.returncode != 0:
        print(proc.stdout, file=sys.stderr)
        raise RuntimeError(
            "calc_hdx failed for {} (exit {})".format(pdb_path.name, proc.returncode)
        )
    summary = out_dir / "{}{}".format(prefix, HDXER_SUMMARY_SUFFIX)
    if not summary.is_file():
        raise FileNotFoundError(
            "Expected {} after calc_hdx on {}".format(summary.name, pdb_path.name)
        )
    return summary


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run HDXer calc_hdx per PDB and build SimulatedHDX.txt for bioce."
    )
    parser.add_argument("pdb_dir", type=Path, help="Directory of ensemble PDB files")
    parser.add_argument("--peptides", type=Path, required=True, help="hdx_peptides.txt")
    parser.add_argument("--exp", type=Path, required=True, help="hdx_exp.txt (observation order)")
    parser.add_argument(
        "-o", "--output-dir",
        type=Path,
        default=Path("hdxer_calc"),
        help="Working directory for calc_hdx outputs [default: hdxer_calc]",
    )
    parser.add_argument(
        "--simulated",
        type=Path,
        default=Path("SimulatedHDX.txt"),
        help="Output SimulatedHDX.txt [default: SimulatedHDX.txt]",
    )
    parser.add_argument(
        "--method",
        default="BestVendruscolo",
        choices=["BestVendruscolo", "PerssonHalle"],
        help="HDXer predictive model [default: BestVendruscolo]",
    )
    parser.add_argument(
        "--exp-time-unit",
        choices=("seconds", "minutes"),
        default="seconds",
        help="Time unit in --exp [default: seconds]",
    )
    parser.add_argument(
        "--python",
        default=sys.executable,
        help="Python interpreter with HDXer installed [default: current]",
    )
    parser.add_argument(
        "--skip-calc",
        action="store_true",
        help="Only convert existing calc_hdx outputs in --output-dir",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print calc_hdx commands without running",
    )
    parser.add_argument(
        "--write-exp-for-hdxer",
        action="store_true",
        help="Write HDXer-format experimental file into output-dir",
    )
    args = parser.parse_args(argv)

    peptides = parse_peptides_file(args.peptides)
    observations = parse_exp_observations(args.exp, peptides)
    times_min = observations_to_times_min(observations, args.exp_time_unit)

    out_dir = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    segfile = out_dir / "segfile.txt"
    write_segfile(peptides, segfile)

    expfile = None
    if args.write_exp_for_hdxer:
        expfile = out_dir / "expt_dfracs.dat"
        write_hdxer_expfile(peptides, observations, expfile, args.exp_time_unit)

    summary_files = []
    if not args.skip_calc:
        calc_hdx = find_calc_hdx()
        pdbs = list_pdbs(args.pdb_dir)
        print("Running calc_hdx on {} structures → {}".format(len(pdbs), out_dir))
        for pdb in pdbs:
            prefix = pdb.stem + "_"
            summary = run_calc_hdx(
                calc_hdx,
                pdb,
                segfile,
                expfile,
                times_min,
                out_dir,
                prefix,
                args.method,
                args.python,
                args.dry_run,
            )
            summary_files.append(summary)
            print("  {}".format(pdb.name))
        if args.dry_run:
            return 0
    else:
        summary_files = sorted(out_dir.glob("*{}".format(HDXER_SUMMARY_SUFFIX)))
        if not summary_files:
            raise ValueError("No *{} in {}".format(HDXER_SUMMARY_SUFFIX, out_dir))

    sim, labels = build_simulated_matrix(
        summary_files,
        observations,
        exp_time_unit=args.exp_time_unit,
    )
    write_simulated_matrix(sim, args.simulated)
    print(
        "Wrote {} ({} obs × {} structures: {})".format(
            args.simulated, sim.shape[0], sim.shape[1], ", ".join(labels[:5])
            + ("..." if len(labels) > 5 else ""),
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())

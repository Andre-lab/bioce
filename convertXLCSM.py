#!/usr/bin/env python3
"""
Convert Proteome Discoverer / XlinkX CSM exports (PXD033748) to bioce XL restraints.

Usage:
  python convertXLCSM.py nsp7-11_XLMS_CSM.xlsx -o serve/examples/nsp7-11_xl_restraints.txt
  python convertXLCSM.py MproC145A_nsp7-10_XLMS_CSM.xlsx --include-inter \\
      --chain-map nsp7-10=A --chain-map MproC145A=B -o serve/examples/Mpro_xl.txt

See docs/XL_PXD033748.md.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

try:
    import pandas as pd
except ImportError as exc:
    raise SystemExit("pandas + openpyxl required: pip install pandas openpyxl") from exc

COL_POS_A = "Leading Protein Position A"
COL_POS_B = "Leading Protein Position B"
COL_TYPE = "Crosslink Type"
COL_SCORE = "XlinkX Score"
COL_ACC_A = "Protein Accession A"
COL_ACC_B = "Protein Accession B"


def _norm_acc(name: str) -> str:
    return (name or "").strip()


def read_csm(path: Path) -> pd.DataFrame:
    df = pd.read_excel(path, sheet_name=0)
    required = {COL_POS_A, COL_POS_B, COL_TYPE, COL_SCORE, COL_ACC_A, COL_ACC_B}
    missing = required - set(df.columns)
    if missing:
        raise ValueError("Missing columns in {}: {}".format(path, ", ".join(sorted(missing))))
    return df


def dedupe_pairs(
    df: pd.DataFrame,
    min_score: float,
    xl_type: Optional[str],
    include_inter: bool,
) -> List[dict]:
    """Return unique crosslinks keeping the highest XlinkX score per pair."""
    work = df[df[COL_SCORE] >= min_score].copy()
    if xl_type:
        work = work[work[COL_TYPE].str.lower() == xl_type.lower()]
    elif not include_inter:
        work = work[work[COL_TYPE].str.lower() == "intra"]

    best: Dict[Tuple, dict] = {}
    for _, row in work.iterrows():
        acc_a = _norm_acc(str(row[COL_ACC_A]))
        acc_b = _norm_acc(str(row[COL_ACC_B]))
        pos_a = int(row[COL_POS_A])
        pos_b = int(row[COL_POS_B])
        score = float(row[COL_SCORE])
        xl_kind = str(row[COL_TYPE]).lower()

        if xl_kind == "intra" and acc_a == acc_b:
            key = ("intra", acc_a, tuple(sorted((pos_a, pos_b))))
            chain_i, chain_j = acc_a, acc_b
            res_i, res_j = (pos_a, pos_b) if pos_a <= pos_b else (pos_b, pos_a)
        else:
            key = ("inter", acc_a, pos_a, acc_b, pos_b)
            chain_i, chain_j = acc_a, acc_b
            res_i, res_j = pos_a, pos_b

        rec = {
            "chain_i": chain_i,
            "res_i": res_i,
            "chain_j": chain_j,
            "res_j": res_j,
            "score": score,
            "xl_type": xl_kind,
        }
        if key not in best or score > best[key]["score"]:
            best[key] = rec
    return sorted(best.values(), key=lambda r: (-r["score"], r["res_i"], r["res_j"]))


def apply_chain_map(records: List[dict], chain_map: Dict[str, str]) -> None:
    for rec in records:
        rec["chain_i"] = chain_map.get(rec["chain_i"], rec["chain_i"])
        rec["chain_j"] = chain_map.get(rec["chain_j"], rec["chain_j"])


def apply_offset(records: List[dict], offset: int) -> None:
    for rec in records:
        rec["res_i"] += offset
        rec["res_j"] += offset


def write_restraints(
    records: List[dict],
    path: Path,
    d_max: float,
    tau: float,
    single_chain: bool,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as handle:
        handle.write("# bioce XL restraints from PXD033748 CSM export\n")
        handle.write("# res_i res_j z [d_max] [tau]  OR  chain_i res_i chain_j res_j z [d_max] [tau]\n")
        for rec in records:
            if single_chain:
                handle.write(
                    "{} {} 1 {} {}\n".format(rec["res_i"], rec["res_j"], d_max, tau)
                )
            else:
                handle.write(
                    "{} {} {} {} 1 {} {}\n".format(
                        rec["chain_i"], rec["res_i"],
                        rec["chain_j"], rec["res_j"],
                        d_max, tau,
                    )
                )


def parse_chain_map(items: Iterable[str]) -> Dict[str, str]:
    mapping: Dict[str, str] = {}
    for item in items:
        if "=" not in item:
            raise ValueError("Chain map must be NAME=CHAIN, got {!r}".format(item))
        src, dst = item.split("=", 1)
        mapping[src.strip()] = dst.strip()
    return mapping


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Convert XlinkX CSM Excel to bioce xl_restraints.txt"
    )
    parser.add_argument("csm_xlsx", help="*_XLMS_CSM.xlsx from PRIDE PXD033748")
    parser.add_argument("-o", "--output", required=True, help="Output restraints file")
    parser.add_argument(
        "--min-score",
        type=float,
        default=100.0,
        help="Minimum XlinkX score per unique pair [default: 100]",
    )
    parser.add_argument(
        "--type",
        dest="xl_type",
        default=None,
        choices=["Intra", "Inter", "intra", "inter"],
        help="Keep only Intra or Inter crosslinks",
    )
    parser.add_argument(
        "--include-inter",
        action="store_true",
        help="Include inter-protein links (requires --chain-map for bioce)",
    )
    parser.add_argument(
        "--chain-map",
        action="append",
        default=[],
        metavar="ACC=CHAIN",
        help="Map protein accession to PDB chain id (repeatable)",
    )
    parser.add_argument(
        "--offset",
        type=int,
        default=0,
        help="Add to all residue numbers for PDB numbering [default: 0]",
    )
    parser.add_argument("--d-max", type=float, default=30.0, help="Max Cα distance (Å)")
    parser.add_argument("--tau", type=float, default=3.0, help="Sigmoid width (Å)")
    parser.add_argument(
        "--single-chain",
        action="store_true",
        help="Write res_i res_j format (default for pure Intra same construct)",
    )
    args = parser.parse_args(argv)

    path = Path(args.csm_xlsx)
    if not path.is_file():
        print("File not found: {}".format(path), file=sys.stderr)
        return 1

    df = read_csm(path)
    records = dedupe_pairs(df, args.min_score, args.xl_type, args.include_inter)
    if not records:
        print("No crosslinks passed filters.", file=sys.stderr)
        return 1

    chain_map = parse_chain_map(args.chain_map)
    if chain_map:
        apply_chain_map(records, chain_map)
    if args.offset:
        apply_offset(records, args.offset)

    single_chain = args.single_chain
    if not single_chain and not args.include_inter:
        accs = {rec["chain_i"] for rec in records} | {rec["chain_j"] for rec in records}
        single_chain = len(accs) == 1 and all(
            rec["chain_i"] == rec["chain_j"] for rec in records
        )

    out = Path(args.output)
    write_restraints(records, out, args.d_max, args.tau, single_chain=single_chain)
    print("Wrote {} crosslinks to {}".format(len(records), out))
    return 0


if __name__ == "__main__":
    sys.exit(main())

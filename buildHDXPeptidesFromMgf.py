#!/usr/bin/env python3
"""
Build bioce hdx_peptides.txt from PXD033698 pepsin MGF + nsp7-11 construct sequence.

Matches MGF precursor masses to in-silico pepsin peptides on the Yadav et al.
2022 nsp7-11 expression construct (P0DTC1 residues 3860-4405, 546 aa; same
database as PXD033748 XL CSM / SASBDB SASDP33).

Usage:
  python buildHDXPeptidesFromMgf.py \\
      data/PXD033698/nsp7-11/msms/nsp7-11_MSMS_Pepsin_5M_Urea.mgf \\
      -o serve/examples/nsp7-11_hdx/hdx_peptides.txt

See docs/HDX_PXD033698_nsp7-11.md.
"""
from __future__ import annotations

import argparse
import re
import sys
import urllib.request
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

# Yadav nsp7-11 construct on P0DTC1 (1-based inclusive UniProt indices).
NSP7_11_UNIPROT_START = 3860
NSP7_11_UNIPROT_END = 4405
DEFAULT_CHAIN = "A"


def fetch_construct_sequence(
    uniprot_accession: str = "P0DTC1",
    start: int = NSP7_11_UNIPROT_START,
    end: int = NSP7_11_UNIPROT_END,
) -> str:
    url = "https://rest.uniprot.org/uniprotkb/{}.fasta".format(uniprot_accession)
    with urllib.request.urlopen(url, timeout=60) as handle:
        seq = "".join(
            line.strip()
            for line in handle.read().decode().splitlines()
            if not line.startswith(">")
        )
    return seq[start - 1 : end]


def _residue_masses() -> Dict[str, float]:
    return {
        "A": 71.03711,
        "R": 156.10111,
        "N": 114.04293,
        "D": 115.02694,
        "C": 103.00919,
        "E": 129.04259,
        "G": 57.02146,
        "H": 137.05891,
        "I": 113.08406,
        "L": 113.08406,
        "K": 128.09496,
        "M": 131.04049,
        "F": 147.06841,
        "P": 97.05276,
        "Q": 128.05858,
        "S": 87.03203,
        "T": 101.04768,
        "W": 186.07931,
        "Y": 163.06333,
        "V": 99.06841,
    }


def peptide_mass(peptide: str) -> float:
    return sum(_residue_masses()[aa] for aa in peptide) + 18.010564684


def pepsin_peptides(
    sequence: str,
    min_len: int = 5,
    max_len: int = 40,
) -> List[Tuple[int, int, str, float]]:
    cuts = [0]
    for idx, aa in enumerate(sequence[:-1]):
        if aa in "FLWY" and sequence[idx + 1] != "P":
            cuts.append(idx + 1)
    cuts.append(len(sequence))

    peptides: List[Tuple[int, int, str, float]] = []
    seen = set()
    for i in range(len(cuts)):
        for j in range(i + 1, len(cuts)):
            start_idx, end_idx = cuts[i], cuts[j]
            pep = sequence[start_idx:end_idx]
            if not (min_len <= len(pep) <= max_len):
                continue
            key = (start_idx + 1, start_idx + len(pep))
            if key in seen:
                continue
            seen.add(key)
            peptides.append((key[0], key[1], pep, peptide_mass(pep)))
    return peptides


def parse_mgf_precursor_masses(mgf_path: Path) -> List[float]:
    text = mgf_path.read_text()
    masses = [
        float(match.group(1))
        for match in re.finditer(r"^PEPMASS=(\S+)", text, flags=re.M)
    ]
    if not masses:
        raise ValueError("No PEPMASS entries in {}".format(mgf_path))
    return masses


def match_peptides_to_mgf(
    construct: str,
    precursor_masses: Sequence[float],
    tolerance_da: float = 0.5,
    min_len: int = 5,
    max_len: int = 40,
) -> List[Tuple[int, int, str, float]]:
    theoretical = pepsin_peptides(construct, min_len=min_len, max_len=max_len)
    unique_masses = sorted(set(round(m, 4) for m in precursor_masses))
    matched: Dict[Tuple[int, int], Tuple[str, float]] = {}

    for obs in unique_masses:
        best: Tuple[int, int, str, float] | None = None
        best_delta = tolerance_da
        for start, end, pep, mass in theoretical:
            delta = abs(mass - obs)
            if delta <= best_delta:
                best_delta = delta
                best = (start, end, pep, delta)
        if best is not None:
            key = (best[0], best[1])
            if key not in matched or best[3] < matched[key][1]:
                matched[key] = (best[2], best[3])

    rows = [
        (start, end, pep, err)
        for (start, end), (pep, err) in matched.items()
    ]
    return sorted(rows, key=lambda row: (row[0], row[1]))


def write_hdx_peptides(
    peptides: Sequence[Tuple[int, int, str, float]],
    path: Path,
    chain: str = DEFAULT_CHAIN,
    include_sequence_comments: bool = True,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as handle:
        handle.write(
            "# PXD033698 apo nsp7-11 pepsin peptides (HDX Workbench peptide set)\n"
        )
        handle.write(
            "# Construct: P0DTC1 {}-{} ({} aa); chain {} for single-chain 9A1U models\n".format(
                NSP7_11_UNIPROT_START,
                NSP7_11_UNIPROT_END,
                NSP7_11_UNIPROT_END - NSP7_11_UNIPROT_START + 1,
                chain,
            )
        )
        handle.write("# chain start end\n")
        for start, end, pep, err in peptides:
            if include_sequence_comments:
                handle.write("# {} Δm={:.3f}\n".format(pep, err))
            handle.write("{} {} {}\n".format(chain, start, end))


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build hdx_peptides.txt from PXD033698 pepsin MGF."
    )
    parser.add_argument("mgf", type=Path, help="Peptide identification MGF file")
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path("serve/examples/nsp7-11_hdx/hdx_peptides.txt"),
        help="Output hdx_peptides.txt path",
    )
    parser.add_argument("--chain", default=DEFAULT_CHAIN, help="PDB chain id [A]")
    parser.add_argument(
        "--tolerance",
        type=float,
        default=0.5,
        help="Max |Δm| (Da) for MGF mass matching [default: 0.5]",
    )
    parser.add_argument(
        "--write-fasta",
        type=Path,
        default=None,
        help="Optional: write construct FASTA alongside peptides",
    )
    parser.add_argument(
        "--no-seq-comments",
        action="store_true",
        help="Omit peptide sequence comments",
    )
    args = parser.parse_args(argv)

    construct = fetch_construct_sequence()
    masses = parse_mgf_precursor_masses(args.mgf)
    peptides = match_peptides_to_mgf(
        construct,
        masses,
        tolerance_da=args.tolerance,
    )
    if not peptides:
        raise SystemExit(
            "No peptides matched (try increasing --tolerance or check MGF path)."
        )

    write_hdx_peptides(
        peptides,
        args.output,
        chain=args.chain,
        include_sequence_comments=not args.no_seq_comments,
    )
    if args.write_fasta:
        args.write_fasta.parent.mkdir(parents=True, exist_ok=True)
        args.write_fasta.write_text(
            ">nsp7-11_P0DTC1_{}_{} Yadav2022_construct\n{}\n".format(
                NSP7_11_UNIPROT_START,
                NSP7_11_UNIPROT_END,
                construct,
            )
        )
        print("Wrote construct FASTA: {}".format(args.write_fasta))

    print(
        "Wrote {} ({} peptides from {} MGF spectra)".format(
            args.output, len(peptides), len(masses)
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())

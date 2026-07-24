#!/usr/bin/env python3
"""
Generate HDX-MS diagnostic plots from bioce input files.

Experimental only:
  python plotHDX.py --peptides hdx_peptides.txt --exp hdx_exp.txt -o plots/

With model comparison (post-inference):
  python plotHDX.py --peptides hdx_peptides.txt --exp hdx_exp.txt \\
      --sim SimulatedHDX.txt --weights weights.txt -o plots/

See hdx_plots.py and docs/HDX_PXD033698_nsp7-11.md.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from hdx_plots import load_hdx_dataset, load_predictions_from_sim, save_all_hdx_plots


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="HDX-MS plots for bioce peptide×time data")
    parser.add_argument("--peptides", required=True, type=Path, help="hdx_peptides.txt")
    parser.add_argument("--exp", required=True, type=Path, help="hdx_exp.txt or hdx_exp.dat")
    parser.add_argument("-o", "--output", required=True, type=Path, help="Output directory")
    parser.add_argument("--sim", type=Path, default=None, help="SimulatedHDX.txt matrix")
    parser.add_argument("--weights", type=Path, default=None, help="Ensemble weights (1-D)")
    parser.add_argument("--dpi", type=int, default=150)
    args = parser.parse_args(argv)

    if not args.peptides.is_file():
        print("Peptides file not found: {}".format(args.peptides), file=sys.stderr)
        return 1
    if not args.exp.is_file():
        print("Experimental file not found: {}".format(args.exp), file=sys.stderr)
        return 1
    if (args.sim is None) ^ (args.weights is None):
        print("Provide both --sim and --weights for model comparison plots", file=sys.stderr)
        return 1

    dataset = load_hdx_dataset(args.peptides, args.exp)
    has_model = args.sim is not None and args.weights is not None
    if has_model:
        load_predictions_from_sim(dataset, args.sim, args.weights)

    paths = save_all_hdx_plots(
        dataset,
        args.output,
        dpi=args.dpi,
        include_model_plots=has_model,
    )
    print("Wrote {} plot(s) to {}".format(len(paths), args.output))
    for name, path in paths.items():
        print("  {}: {}".format(name, path))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

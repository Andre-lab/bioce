#! /usr/bin/env python
"""
Build HDX simulated matrix for multimodal Bayesian inference.

Expected per-structure uptake files in a directory (one file per conformer), each with
the same number of lines (flattened peptide×time observations). Lines are either
``uptake`` or ``time uptake``.

Usage: python prepareHDX.py --help
"""
from __future__ import print_function

import os
import optparse

import numpy as np


def _read_uptake_column(path):
    data = np.genfromtxt(path, dtype=np.float64)
    if data.ndim == 1:
        return data
    if data.shape[1] == 1:
        return data[:, 0]
    if data.shape[1] >= 2:
        return data[:, 1]
    raise ValueError("Cannot parse uptake from {}".format(path))


def build_hdx_matrix(dir_name, suffix=".hdx", out_sim="SimulatedHDX.txt"):
    files = sorted(
        f
        for f in os.listdir(dir_name)
        if f.endswith(suffix) or (suffix == ".hdx" and f.endswith(".txt"))
    )
    if not files:
        raise RuntimeError(
            "No *{} files in {}; use --suffix to match your naming".format(
                suffix, dir_name
            )
        )

    columns = []
    n_obs = None
    for fname in files:
        col = _read_uptake_column(os.path.join(dir_name, fname))
        if n_obs is None:
            n_obs = col.size
        elif col.size != n_obs:
            raise ValueError(
                "Inconsistent observation count in {} ({} vs {})".format(
                    fname, col.size, n_obs
                )
            )
        columns.append(col)

    sim = np.column_stack(columns)
    np.savetxt(out_sim, sim, fmt="%.8g")
    print("Wrote {} ({} observations × {} structures)".format(
        out_sim, sim.shape[0], sim.shape[1]
    ))
    return out_sim


if __name__ == "__main__":
    usage = "usage: %prog [options]"
    parser = optparse.OptionParser(usage=usage, version="0.1")
    parser.add_option(
        "-d",
        "--hdx_dir",
        dest="dir_name",
        help="Directory with per-structure predicted HDX uptake files",
    )
    parser.add_option(
        "-o",
        "--output",
        dest="output",
        default="SimulatedHDX.txt",
        help="Output simulated matrix [default: SimulatedHDX.txt]",
    )
    parser.add_option(
        "--suffix",
        dest="suffix",
        default=".hdx",
        help="Filename suffix for structure files [default: .hdx]",
    )
    options, _ = parser.parse_args()
    if not options.dir_name:
        parser.error("-d/--hdx_dir is required")
    build_hdx_matrix(options.dir_name, suffix=options.suffix, out_sim=options.output)

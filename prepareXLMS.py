#! /usr/bin/env python
"""
Build XL-MS distance matrix for multimodal Bayesian inference.

Each per-structure file lists one distance per crosslink (same order as
xl_restraints.dat). Lines: ``distance`` or ``res_i res_j distance``.

Usage: python prepareXLMS.py --help
"""
from __future__ import print_function

import os
import optparse

import numpy as np


def _read_distance_column(path):
    data = np.genfromtxt(path, dtype=np.float64)
    if data.ndim == 0:
        return np.asarray([float(data)])
    if data.ndim == 1:
        return data
    return data[:, -1]


def build_xl_matrix(dir_name, suffix=".xldist", out_sim="SimulatedXLdistances.txt"):
    files = sorted(
        f
        for f in os.listdir(dir_name)
        if f.endswith(suffix) or (suffix == ".xldist" and f.endswith(".txt"))
    )
    if not files:
        raise RuntimeError(
            "No *{} files in {}; use --suffix to match your naming".format(
                suffix, dir_name
            )
        )

    columns = []
    n_xl = None
    for fname in files:
        col = _read_distance_column(os.path.join(dir_name, fname))
        if n_xl is None:
            n_xl = col.size
        elif col.size != n_xl:
            raise ValueError(
                "Inconsistent crosslink count in {} ({} vs {})".format(
                    fname, col.size, n_xl
                )
            )
        columns.append(col)

    sim = np.column_stack(columns)
    np.savetxt(out_sim, sim, fmt="%.8g")
    print("Wrote {} ({} crosslinks × {} structures)".format(
        out_sim, sim.shape[0], sim.shape[1]
    ))
    return out_sim


if __name__ == "__main__":
    usage = "usage: %prog [options]"
    parser = optparse.OptionParser(usage=usage, version="0.1")
    parser.add_option(
        "-d",
        "--xl_dir",
        dest="dir_name",
        help="Directory with per-structure crosslink distance files",
    )
    parser.add_option(
        "-o",
        "--output",
        dest="output",
        default="SimulatedXLdistances.txt",
        help="Output distance matrix [default: SimulatedXLdistances.txt]",
    )
    parser.add_option(
        "--suffix",
        dest="suffix",
        default=".xldist",
        help="Filename suffix [default: .xldist]",
    )
    options, _ = parser.parse_args()
    if not options.dir_name:
        parser.error("-d/--xl_dir is required")
    build_xl_matrix(options.dir_name, suffix=options.suffix, out_sim=options.output)

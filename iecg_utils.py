#!/usr/bin/env python3
# Copyright (C) University of Oregon
# SPDX-License-Identifier: GPL-3.0-only
"""Release safeguards for the established IECG scripts."""
from pathlib import Path
import math
import numpy as np


def ensure_new_output(root, name):
    if (Path(root) / name).exists() or Path(name).exists():
        raise FileExistsError("Output already exists; use a fresh working directory.")


def check_rdf(h):
    if not np.all(np.isfinite(h)) or np.any(1.0 + h <= 0):
        raise ValueError("Nonfinite or nonpositive g(r); check input parameters and grid.")


def force_cutoff(r, f, index, density, nmon, factor=1.0):
    """Find sign-changing roots by linear interpolation, then size the lattice.

    The first two force samples are treated as in the historical implementation.
    """
    roots = []
    for i in range(2, len(r)):
        if f[i-1] * f[i] < 0:
            root = r[i-1] - f[i-1] * (r[i]-r[i-1]) / (f[i]-f[i-1])
            roots.append(float(root))
        if len(roots) == index:
            break
    if len(roots) < index:
        raise ValueError("Requested force zero was not found on the grid.")
    cutoff = factor * roots[index-1]
    if not 0 < cutoff < r[-1]:
        raise ValueError("Requested cutoff lies outside the tabulated range.")
    # Choose a cubic lattice with L > 2*cutoff, as required by the example.
    p = max(15, math.floor(2 * cutoff * (density/nmon)**(1/3)) + 1)
    if p > 150:
        raise ValueError("Starting lattice would be too large; review cutoff and inputs.")
    print("Force roots (Angstrom):", roots, "cutoff:", cutoff, "lattice:", p)
    return cutoff, p

#!/usr/bin/env python3
# Copyright (C) University of Oregon
# SPDX-License-Identifier: GPL-3.0-only
"""Compare established IECG examples with their reference data."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import numpy as np

ROOT = Path(__file__).resolve().parents[1]

def verify(model, script, files, atoms, bonds=0, angles=0):
    example = ROOT / "examples" / model
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        shutil.copy2(example / "in.params", work / "in.params")
        result = subprocess.run([sys.executable, str(ROOT / script)], cwd=work,
                                capture_output=True, text=True, check=True)
        assert "RuntimeWarning" not in result.stderr, result.stderr
        output, = work.glob("DATA_OUT*/*")
        for f in files:
            ref = np.loadtxt(example / "reference" / f)
            new = np.loadtxt(output / f)
            assert np.isfinite(new).all(), f
            np.testing.assert_allclose(new, ref, rtol=1e-7, atol=1e-9)
            print(f"{model}: {f}: max absolute difference {np.max(np.abs(new-ref)):.3e}")
        g = 1 + np.loadtxt(output / files[0])[:,1]
        assert g.min() > 0
        print(f"{model}: minimum g(r) = {g.min():.12f}")
        for table in output.iterdir():
            if table.name.startswith(("potl_", "bond_", "Vang_", "pmf_")):
                t = np.loadtxt(table, skiprows=2)
                assert np.isfinite(t).all()
                assert np.all(np.diff(t[:,1]) > 0)
        conf, = output.glob("startconf*")
        lines = conf.read_text().splitlines()
        sections = {}
        for tag in ("Atoms", "Bonds", "Angles"):
            if tag == "Atoms" or bonds:
                start = next(i for i,l in enumerate(lines) if l.strip() == tag)
                end = next((i for i in range(start+1,len(lines)) if lines[i].strip() in ("Atoms","Bonds","Angles")),len(lines))
                sections[tag] = np.array([l.split() for l in lines[start+1:end] if l.strip()],dtype=float)
        assert len(sections["Atoms"]) == atoms
        assert np.array_equal(sections["Atoms"][:,0], np.arange(1,atoms+1))
        if bonds:
            assert len(sections["Bonds"]) == bonds and len(sections["Angles"]) == angles
            ids = sections["Atoms"][:,1]
            for tag,n in (("Bonds",2),("Angles",3)):
                indices = sections[tag][:,-n:].astype(int) - 1
                assert indices.min() >= 0 and indices.max() < atoms
                assert np.all(ids[indices] == ids[indices[:,0,None]])
        bounds = next(l.split() for l in lines if l.strip().endswith("xlo xhi"))
        length = float(bounds[1])-float(bounds[0])
        pair = next(l.split() for l in (output/"in.soft").read_text().splitlines() if l.startswith("pair_coeff"))
        assert 2*float(pair[-1]) < length
        print(f"{model}: configuration and cutoff checks passed")

if __name__ == "__main__":
    verify("softsphere", "potential_softsphere.py",
           ["hccr.txt","cccr.txt","vccr.txt","dccr.txt"], 4096)
    verify("multiblob", "potential_blockav.py",
           ["hbbr.dat","cbbr.dat","Ubbr.dat","Fbbr.dat"], 20250, 16875, 13500)
    print("Both reference calculations passed.")

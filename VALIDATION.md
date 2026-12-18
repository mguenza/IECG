# Numerical validation

The two potential-generation examples were run using Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. Run `python tests/test_examples.py` to reproduce the regression tests in isolated temporary working directories.

| Quantity | Soft sphere (30 monomers) | Multiblob (300 monomers, 6 blobs) |
|---|---:|---:|
| Maximum absolute difference, radial h | 1.11e-16 | 0 |
| Maximum absolute difference, radial c | 5.11e-15 | 0 |
| Maximum absolute difference, pair potential (kcal/mol) | 5.77e-15 | 0 |
| Maximum absolute difference, pair force (kcal/mol/Å) | 1.67e-14 | 3.50e-17 |
| Minimum computed g(r) | 0.456546109089 | 0.655351863627 |
| Pair cutoff (Å) | 78.11309025 | 70.45031208 |
| Starting box length (Å) | 158.26073181 | 313.18619440 |
| Chains in starting configuration | 4096 | 3375 |

The soft-sphere reference is archived numerical output from M. G. Guenza's 2022 Python 3 calculation. The multiblob reference was independently computed from the historical 2018 University of Oregon distribution using the original potential-generation formulas, with Python 3 syntax and SciPy import compatibility changes. The latter reference is not an archived 2018 output. The only difference in the multiblob radial force array is at the last two points, because the historical differentiation routine failed to fill those points.

The tests verify that the radial reference arrays match within a numerical tolerance, the radial pair distributions remain positive, the generated potential tables are finite and have increasing grid coordinates, the lattice and multiblob topology counts are consistent, and the pair cutoff is less than half the box length. These checks establish numerical reproduction of the two examples, not validation of the theory for all state points or of subsequent LAMMPS simulations.

The LAMMPS executable was not available in the test environment; generated input templates and starting configurations have not been exercised in LAMMPS. No new physical results, pressure or trajectory validation are claimed here.

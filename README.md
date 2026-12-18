# Integral Equation Coarse-Graining (IECG)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25364566.svg)](https://doi.org/10.5281/zenodo.25364566)

**Original University of Oregon Software — Ongoing Development**

Copyright © University of Oregon

## Overview

The Integral Equation Coarse-Graining (IECG) framework is a theoretical and computational approach to the multiscale modeling of macromolecular liquids, developed by Professor Marina G. Guenza and co-workers at the University of Oregon.

Rooted in the statistical mechanics of liquids and the analytical solution of integral equations, IECG provides a physically based description of macromolecular systems across different levels of spatial resolution, from atomistic representations to highly coarse-grained models.

The development of IECG has been documented in a series of research publications addressing the derivation of effective interactions, structural and thermodynamic consistency, transferability, computational efficiency, and the relationship between coarse-grained and atomistic descriptions.

IECG is an active research project. Both the theoretical framework and its computational implementation continue to evolve within the Guenza research group.

This repository provides the original University of Oregon implementation of IECG, together with subsequent software developments, documentation, examples, and references to the scientific literature.

The software was originally distributed through:

https://iecgsim.uoregon.edu/

## Theory and Review Articles

For comprehensive presentations of the IECG framework, its theoretical foundations, and its applications, readers are referred to:

- M. G. Guenza, *Structural and thermodynamic consistency in coarse-grained models of macromolecules*, Journal of Physics: Conference Series **640**, 012009 (2015). https://doi.org/10.1088/1742-6596/640/1/012009

- M. G. Guenza, M. Dinpajooh, J. McCarty, and I. Y. Lyubimov, *Accuracy, Transferability, and Efficiency of Coarse-Grained Models of Molecular Liquids*, Journal of Physical Chemistry B **122**, 10257–10278 (2018). https://doi.org/10.1021/acs.jpcb.8b06687

- M. G. Guenza, *Everything You Want to Know About Coarse-Graining and Never Dared to Ask: Macromolecules as a Key Example*, WIREs Computational Molecular Science **15**, e70022 (2025). https://doi.org/10.1002/wcms.70022

A more extensive bibliography of the foundational IECG publications, subsequent theoretical developments, and applications is provided in [PUBLICATIONS.md](PUBLICATIONS.md).

## Included implementations

| Script | Representation |
| --- | --- |
| `potential_softsphere.py` | One soft sphere per chain; based on M. G. Guenza's 2022 Python 3 implementation |
| `potential_blockav.py` | Multiple soft blobs per chain, using the established constant-`c0` theory; includes Hayden Brandt's modernization |
| `fofrfunc.py`, `derivtif.py`, `iecg_utils.py` | Numerical integration, differentiation and release safeguards |

This distribution focuses on potential generation for homogeneous homopolymer liquids at specified thermodynamic state points. The user supplies the monomer direct correlation parameter `c0` (negative for these examples). This release does not implement density-dependent updates in NPT, general polymer mixtures, or the newer theoretical extensions under development.

## Installation and reproducible examples

On Linux or macOS, use Python 3 and install NumPy and SciPy:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

From the repository root, run each example in its own directory:

```bash
ROOT="$PWD"
(cd examples/softsphere && python "$ROOT/potential_softsphere.py")
(cd examples/multiblob && python "$ROOT/potential_blockav.py")
```

The examples write output under `DATA_OUT_SoftSphere` or `DATA_OUT_MB_AVE` inside their working directories. Each input file is named `in.params`. Use a fresh directory for each subsequent calculation; the scripts reject an existing output with the same name. See [examples/README.md](examples/README.md) for parameter descriptions and output details.

To run the independent numerical regression tests (which use temporary directories and leave the examples unchanged):

```bash
python tests/test_examples.py
```

See [VALIDATION.md](VALIDATION.md) for benchmark provenance and numerical results. The generated LAMMPS input files and starting configurations are preliminary templates; full MD simulations have not been validated for this release. Use the selected potential only at its intended thermodynamic state and check the simulation setup, units and cutoff before production runs.

## Ongoing Development

New theoretical developments and computational capabilities will be incorporated into this repository as they become available for public distribution. Individual software releases will be versioned and documented to ensure reproducibility and appropriate scientific attribution.

## Scientific Attribution

Researchers using the IECG theoretical framework are requested to cite the relevant original theoretical publications. Researchers using the software are additionally requested to cite the corresponding software release.

## Authors and Contributors

The original software developers and contributors to subsequent implementations are documented in [AUTHORS.md](AUTHORS.md).

The development of IECG has been supported by the National Science Foundation and the University of Oregon.

## License

The software is distributed under the GNU General Public License, version 3 (GPL-3.0). See the [LICENSE](LICENSE) file for the complete license terms.

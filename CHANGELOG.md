# IECG Software — Development and Release History

The Integral Equation Coarse-Graining (IECG) software is continuously developed within the research group of Professor Marina G. Guenza at the University of Oregon.

## Historical Software Distribution

The original IECG software was distributed through the University of Oregon website:

https://iecgsim.uoregon.edu/

The original distribution was governed by the University of Oregon IECG Software Academic Commons License Agreement.

## 2018 — Extensions to the original implementation

- Modifications and extensions by M. Dinpajooh, as recorded in the original source headers.

## 2022 — Soft-sphere Python 3 implementation

- M. G. Guenza updated the soft-sphere code to Python 3, vectorized form-factor calculations, and introduced input parameters for cutoff selection, monomer mass and simulation timestep.
- The archived September 2022 calculation (30 monomers, one sphere per chain) provides the soft-sphere regression benchmark for this release.

## 2026 — Transition to Open-Source Distribution

- Establishment of the official IECG GitHub repository.
- Transition to the GNU General Public License, version 3 (GPL-3.0), for the new software release.
- Preservation and documentation of the original software's scientific provenance.
- Preparation of updated software and documentation for public distribution.

### Version 2.0.0 — First open-source release

- Combine the established soft-sphere implementation and Hayden Brandt's modernized constant-c0 multiblob implementation.
- Restore original developer acknowledgments and include historical scientific references.
- Use the current NumPy text writer and SciPy integration imports.
- Evaluate form factors at k=0 using their analytic limits; reject invalid inputs and nonpositive computed pair distributions.
- Correct the final two points in the historical derivative routine.
- Restore generation of the multiblob ring-on-lattice starting configuration, including integer molecule IDs, and the historical cutoff rule (1.2 times the first force zero).
- Check that the requested force zero exists and the example box is larger than twice the cutoff.
- Correct the NVE template's misspelled unfix command.
- Add example input files, reference numerical data and regression tests. Full molecular dynamics trajectory validation is outside the scope of these tests.

## Future Releases

Subsequent software releases will document new features, theoretical developments, computational improvements, corrections, and contributors.

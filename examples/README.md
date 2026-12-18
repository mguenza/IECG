# IECG reference examples

Run each example from its directory with the corresponding script as described in the top-level README. All input values are in the same order as the original distribution. The `reference/` files contain the established numerical benchmark, not simulation trajectories.

## Soft sphere

The 2022 example is from M. G. Guenza's archive; it describes 30 monomers per chain, one soft sphere per chain, at 503.168 K and monomer density 0.031 Å⁻³.

| Line | Parameter |
|---|---|
| 1 | Monomer number density (Å⁻³) |
| 2 | Number of monomers per chain |
| 3 | Chain squared radius of gyration (Å²) |
| 4 | Monomer direct correlation parameter c0 (Å³) |
| 5 | Temperature (K) |
| 6 | Index of force zero selected for cutoff (1–4) |
| 7 | Ensemble: 1 NVT; 2 NVE |
| 8 | Monomer mass (g/mol) |
| 9 | Timestep in the generated LAMMPS template (fs) |

The soft-sphere grid uses the historical 2022 settings: 4,001 radial samples in reduced distance r/Rg at spacing 0.01, and 4,000 reciprocal samples at spacing 0.01 in kRg. The output includes hccr.txt, cccr.txt, vccr.txt, dccr.txt, form factors, the tabulated potential, a starting configuration and an input template. The radial output files use distances in Å, and the potential and force files use kcal/mol and kcal/(mol Å).

## Multiblob

The historical distributed input describes 300 monomers per chain mapped to 6 blobs, at 503.17 K and number density 0.03296 Å⁻³.

| Line | Parameter |
|---|---|
| 1 | Monomer number density (Å⁻³) |
| 2 | Number of monomers per chain |
| 3 | Number of blobs per chain (integer, at least 3 for this implementation) |
| 4 | Chain squared radius of gyration (Å²) |
| 5 | Monomer direct correlation parameter c0 (Å³) |
| 6 | Temperature (K) |
| 7 | Radial integration-grid spacing (reduced distance r/Rgb) |
| 8 | Reciprocal integration-grid spacing (reduced wavevector kRgb) |
| 9 | Number of radial grid points; reciprocal grid has one fewer point |
| 10 | Ensemble: 1 NVT; 2 NVE |

The code uses Rgb = Rg/sqrt(number of blobs), a monomer mass of 14 g/mol and a template timestep of 10 fs. It generates the historical intermolecular pair table, bonded and angle tables, form factors and correlation functions, a ring-on-lattice starting configuration, and a sample LAMMPS input. In particular hbbr.dat, cbbr.dat, Ubbr.dat and Fbbr.dat have distances in Å; the latter two give potential in kcal/mol and force in kcal/(mol Å). Other diagnostic files retain the historical grid and normalization conventions. The pair cutoff is 1.2 times the first sign-changing zero of the computed force.

Both input templates are illustrative, not validated production workflows. The lattice configurations are initial configurations, not equilibrated melts. NPT and density-dependent potential updates are not implemented.

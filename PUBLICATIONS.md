# Integral Equation Coarse-Graining (IECG): Scientific Publications

The Integral Equation Coarse-Graining (IECG) framework was developed by Marina G. Guenza and co-workers at the University of Oregon. Its development began with analytical liquid-state theory for coarse-grained macromolecular fluids in 2004 and has continued through successive theoretical and computational advances.

This bibliography documents the scientific foundations of IECG, its extensions to different polymer architectures and resolutions, its thermodynamic properties, and related multiscale equilibration and dynamical reconstruction methods. The references are organized by research direction and, within each section, chronologically. Review articles and book chapters provide a comprehensive introduction to the framework.

The original University of Oregon software distribution is available at the [IECG website](https://iecgsim.uoregon.edu/). Additional scientific information is available on the [Guenza research group website](https://guenzalab.uoregon.edu/coarse-graining-and-multiscale-modeling/).

## Contents

- [1. Review articles and book chapters](#1-review-articles-and-book-chapters)
- [2. Foundational theoretical developments](#2-foundational-theoretical-developments)
- [3. Polymer mixtures, blends and block copolymers](#3-polymer-mixtures-blends-and-block-copolymers)
- [4. Analytical effective potentials and variable-resolution coarse-graining](#4-analytical-effective-potentials-and-variable-resolution-coarse-graining)
- [5. Structural and thermodynamic consistency](#5-structural-and-thermodynamic-consistency)
- [6. Multiscale equilibration, structural reconstruction and backmapping](#6-multiscale-equilibration-structural-reconstruction-and-backmapping)
- [7. Density dependence, computational efficiency and advanced thermodynamics](#7-density-dependence-computational-efficiency-and-advanced-thermodynamics)
- [8. Dynamical reconstruction of coarse-grained polymer liquids](#8-dynamical-reconstruction-of-coarse-grained-polymer-liquids)
- [Doctoral dissertations](#doctoral-dissertations)
- [Continuing development and scientific attribution](#continuing-development-and-scientific-attribution)

## Scientific development of IECG

| Research direction | Period of selected publications | Contributors to the publications listed below |
| --- | --- | --- |
| Foundational analytical theory | 2004–2007 | Guenza, Yatsenko, Sambriski, Nemirovskaya |
| Polymer blends and block copolymers | 2004–2010 | Guenza, Yatsenko, Sambriski, Nemirovskaya, McCarty, Lyubimov |
| Analytical effective potentials and variable-resolution models | 2009–2013 | Guenza, McCarty, Clark, Lyubimov |
| Structural and thermodynamic consistency | 2012–2017 | Guenza, McCarty, Clark, Lyubimov, Copperman, Dinpajooh |
| Dynamical reconstruction | 2010–2013 | Guenza, Lyubimov, McCarty, Clark |
| Multiscale equilibration and backmapping | 2015–2016 | Guenza, Ozog, McCarty, Gossett, Malony |
| Density-dependent potentials and computational efficiency | 2018 | Guenza, Dinpajooh |
| Simultaneous multiresolution modeling | 2019 | Guenza, Dinpajooh |
| Chemical potential | 2024 | Guenza, Dinpajooh, Millis, Donley |

The table summarizes scientific contributions represented in the cited publications; it is not a statement of individual software authorship or copyright ownership. Software developers and contributors are documented separately in [AUTHORS.md](AUTHORS.md).

## 1. Review articles and book chapters

These publications introduce and summarize the theoretical framework, its statistical-mechanical foundations, structural and thermodynamic consistency, transferability, and the relationship between atomistic and coarse-grained descriptions.

- M. G. Guenza. **Structural and thermodynamic consistency in coarse-grained models of macromolecules.** *Journal of Physics: Conference Series* **640**, 012009 (2015). [DOI: 10.1088/1742-6596/640/1/012009](https://doi.org/10.1088/1742-6596/640/1/012009).
- M. G. Guenza. **Thermodynamic consistency and other challenges in coarse-graining models.** *European Physical Journal Special Topics* **224**, 2177–2191 (2015). [DOI: 10.1140/epjst/e2015-02407-x](https://doi.org/10.1140/epjst/e2015-02407-x).
- M. G. Guenza. **Thermodynamically consistent coarse-graining of polymers.** In *Coarse-Grained Modeling of Biomolecules*, G. A. Papoian (ed.), CRC Press (2018 edition), Chapter 2, starting on p. 27. [Open-access manuscript (2015)](https://arxiv.org/abs/1509.08546).
- M. G. Guenza, M. Dinpajooh, J. McCarty, and I. Y. Lyubimov. **Accuracy, transferability, and efficiency of coarse-grained models of molecular liquids.** *Journal of Physical Chemistry B* **122**, 10257–10278 (2018). [DOI: 10.1021/acs.jpcb.8b06687](https://doi.org/10.1021/acs.jpcb.8b06687).
- M. G. Guenza. **Everything you want to know about coarse-graining and never dared to ask: Macromolecules as a key example.** *WIREs Computational Molecular Science* **15**, e70022 (2025). [DOI: 10.1002/wcms.70022](https://doi.org/10.1002/wcms.70022).

## 2. Foundational theoretical developments

The original theory derives coarse-grained intermolecular correlations and effective interactions from liquid-state integral equations. The early work of Yatsenko, Sambriski, Nemirovskaya and Guenza established the analytical description of polymer melts and mixtures as liquids of interacting soft colloidal particles.

- G. Yatsenko, E. J. Sambriski, M. A. Nemirovskaya, and M. Guenza. **Analytical soft-core potentials for macromolecular fluids and mixtures.** *Physical Review Letters* **93**, 257803 (2004). [DOI: 10.1103/PhysRevLett.93.257803](https://doi.org/10.1103/PhysRevLett.93.257803).
- E. J. Sambriski, G. Yatsenko, M. A. Nemirovskaya, and M. G. Guenza. **Analytical coarse-grained description for polymer melts.** *Journal of Chemical Physics* **125**, 234902 (2006). [DOI: 10.1063/1.2404669](https://doi.org/10.1063/1.2404669).

Related early work connecting coarse-grained structure to cooperative polymer dynamics:

- E. J. Sambriski, G. Yatsenko, M. A. Nemirovskaya, and M. G. Guenza. **Bridging length scales in polymer melt relaxation for macromolecules with specific local structures.** *Journal of Physics: Condensed Matter* **19**, 205115 (2007). [DOI: 10.1088/0953-8984/19/20/205115](https://doi.org/10.1088/0953-8984/19/20/205115).

## 3. Polymer mixtures, blends and block copolymers

The formulation of coarse-grained correlations for mixtures and chemically heterogeneous polymers was part of the original development of IECG. These publications extend the theory to polymer blends, diblock copolymers, concentration fluctuations, and thermal and athermal mixtures. The foundational 2004 paper in Section 2 also addresses mixtures.

- G. Yatsenko, E. J. Sambriski, and M. G. Guenza. **Coarse-grained description of polymer blends as interacting soft-colloidal particles.** *Journal of Chemical Physics* **122**, 054907 (2005). [DOI: 10.1063/1.1835271](https://doi.org/10.1063/1.1835271).
- E. J. Sambriski and M. G. Guenza. **Theoretical coarse-graining approach to bridge length scales in diblock copolymer liquids.** *Physical Review E* **76**, 051801 (2007). [DOI: 10.1103/PhysRevE.76.051801](https://doi.org/10.1103/PhysRevE.76.051801).
- J. McCarty, I. Y. Lyubimov, and M. G. Guenza. **Effective soft-core potentials and mesoscopic simulations of binary polymer mixtures.** *Macromolecules* **43**, 3964–3979 (2010). [DOI: 10.1021/ma100052z](https://doi.org/10.1021/ma100052z).
- J. McCarty and M. G. Guenza. **Multiscale modeling of binary polymer mixtures: Scale bridging in the athermal and thermal regime.** *Journal of Chemical Physics* **133**, 094904 (2010). [DOI: 10.1063/1.3483236](https://doi.org/10.1063/1.3483236).

## 4. Analytical effective potentials and variable-resolution coarse-graining

The work of McCarty, Clark, Lyubimov and Guenza develops the analytical effective interactions and variable-resolution descriptions of polymer melts, including representations of polymer chains as interacting soft particles (multiblobs). These papers provide theoretical foundations for the potential calculations in the IECG software.

- J. McCarty, I. Y. Lyubimov, and M. G. Guenza. **Multiscale modeling of coarse-grained macromolecular liquids.** *Journal of Physical Chemistry B* **113**, 11876–11886 (2009). [DOI: 10.1021/jp905071w](https://doi.org/10.1021/jp905071w).
- A. J. Clark and M. G. Guenza. **Mapping of polymer melts onto soft-colloidal chains.** *Journal of Chemical Physics* **132**, 044902 (2010). [DOI: 10.1063/1.3292013](https://doi.org/10.1063/1.3292013).
- A. J. Clark, J. McCarty, and M. G. Guenza. **Effective potentials for representing polymers in melts as chains of interacting soft particles.** *Journal of Chemical Physics* **139**, 124906 (2013). [DOI: 10.1063/1.4821818](https://doi.org/10.1063/1.4821818).

## 5. Structural and thermodynamic consistency

The work of McCarty, Clark, Lyubimov, Copperman, Dinpajooh and Guenza investigates the preservation of structure and thermodynamic properties across different coarse-graining resolutions. Topics include equations of state, pressure, compressibility, excess free energy, and the relation between the effective coarse-grained potential and the thermodynamic state.

- A. J. Clark, J. McCarty, I. Y. Lyubimov, and M. G. Guenza. **Thermodynamic consistency in variable-level coarse graining of polymeric liquids.** *Physical Review Letters* **109**, 168301 (2012). [DOI: 10.1103/PhysRevLett.109.168301](https://doi.org/10.1103/PhysRevLett.109.168301).
- J. McCarty, A. Clark, I. Y. Lyubimov, and M. G. Guenza. **Thermodynamic consistency between analytical integral equation theory and coarse-grained molecular dynamics simulations of homopolymer melts.** *Macromolecules* **45**, 8482–8493 (2012). [DOI: 10.1021/ma301502w](https://doi.org/10.1021/ma301502w).
- J. McCarty, A. J. Clark, J. Copperman, and M. G. Guenza. **An analytical coarse-graining method which preserves the free energy, structural correlations, and thermodynamic state of polymer melts from the atomistic to the mesoscale.** *Journal of Chemical Physics* **140**, 204913 (2014). [DOI: 10.1063/1.4875923](https://doi.org/10.1063/1.4875923).
- A. J. Clark, J. McCarty, and M. G. Guenza. **Comment on “Systematic and simulation-free coarse graining of homopolymer melts: A structure-based study.”** *Journal of Chemical Physics* **143**, 067101 (2015). [DOI: 10.1063/1.4928457](https://doi.org/10.1063/1.4928457).
- M. Dinpajooh and M. G. Guenza. **Thermodynamic consistency in the structure-based integral equation coarse-grained method.** *Polymer* **117**, 282–286 (2017). [DOI: 10.1016/j.polymer.2017.04.025](https://doi.org/10.1016/j.polymer.2017.04.025).

## 6. Multiscale equilibration, structural reconstruction and backmapping

The work of Ozog and co-workers developed automated computational workflows connecting united-atom (UA) and coarse-grained (CG) representations. These studies used IECG to accelerate polymer equilibration at coarse resolution and reconstruct finer-resolution configurations for subsequent equilibration. Earlier work on inverse mapping of structural correlations in polymer mixtures is listed in Section 3.

- D. Ozog, J. McCarty, G. Gossett, A. D. Malony, and M. Guenza. **Fast equilibration of coarse-grained polymeric liquids.** *Journal of Computational Science* **9**, 33–38 (2015). [DOI: 10.1016/j.jocs.2015.04.015](https://doi.org/10.1016/j.jocs.2015.04.015).
- D. Ozog, A. D. Malony, and M. Guenza. **The UA ↔ CG workflow: High performance molecular dynamics of coarse-grained polymers.** *Proceedings of the 24th Euromicro International Conference on Parallel, Distributed, and Network-Based Processing (PDP)*, IEEE, pp. 272–279 (2016). [Bibliographic record](https://dblp.org/rec/conf/pdp/OzogMG16).

## 7. Density dependence, computational efficiency and advanced thermodynamics

The work of Dinpajooh and Guenza extends the treatment of state-dependent effective interactions, the relationship between potential range and simulation efficiency, and the simultaneous representation of polymer chains at different coarse-graining resolutions. The subsequent work with Millis and Donley investigates the chemical potential of polymer liquids in a coarse-grained representation.

- M. Dinpajooh and M. G. Guenza. **On the density dependence of the integral equation coarse-graining effective potential.** *Journal of Physical Chemistry B* **122**, 3426–3440 (2018). [DOI: 10.1021/acs.jpcb.7b10494](https://doi.org/10.1021/acs.jpcb.7b10494).
- M. Dinpajooh and M. G. Guenza. **Coarse-graining simulation approaches for polymer melts: The effect of potential range on computational efficiency.** *Soft Matter* **14**, 7126–7144 (2018). [DOI: 10.1039/C8SM00868J](https://doi.org/10.1039/C8SM00868J).
- M. Dinpajooh and M. G. Guenza. **Can pure polymer liquids be represented at two different resolutions simultaneously?** *Journal of Chemical Physics* **151**, 061102 (2019). [DOI: 10.1063/1.5115791](https://doi.org/10.1063/1.5115791).
- M. Dinpajooh, J. Millis, J. P. Donley, and M. G. Guenza. **Chemical potential of a flexible polymer liquid in a coarse-grained representation.** *Journal of Physical Chemistry B* **128**, 1275–1288 (2024). [DOI: 10.1021/acs.jpcb.3c06795](https://doi.org/10.1021/acs.jpcb.3c06795).

## 8. Dynamical reconstruction of coarse-grained polymer liquids

This complementary research direction addresses the reconstruction of realistic molecular dynamics from coarse-grained simulations. The work of Lyubimov, McCarty, Clark and Guenza provides a theoretical approach to dynamical rescaling distinct from the calculation of equilibrium IECG effective potentials.

- M. G. Guenza. **Theoretical models for bridging timescales in polymer dynamics.** *Journal of Physics: Condensed Matter* **20**, 033101 (2008). Review article. [DOI: 10.1088/0953-8984/20/03/033101](https://doi.org/10.1088/0953-8984/20/03/033101).
- I. Y. Lyubimov, J. McCarty, A. Clark, and M. G. Guenza. **Analytical rescaling of polymer dynamics from mesoscale simulations.** *Journal of Chemical Physics* **132**, 224903 (2010). [DOI: 10.1063/1.3450301](https://doi.org/10.1063/1.3450301).
- I. Y. Lyubimov and M. G. Guenza. **A first-principles approach to rescale the dynamics of simulated coarse-grained macromolecular liquids.** *Physical Review E* **84**, 031801 (2011). [DOI: 10.1103/PhysRevE.84.031801](https://doi.org/10.1103/PhysRevE.84.031801).
- I. Y. Lyubimov and M. G. Guenza. **Theoretical reconstruction of realistic dynamics of highly coarse-grained cis-1,4-polybutadiene melts.** *Journal of Chemical Physics* **138**, 12A546 (2013). [DOI: 10.1063/1.4792367](https://doi.org/10.1063/1.4792367).

## Doctoral dissertations

The following University of Oregon doctoral dissertations provide additional documentation of the scientific and computational development of these methods. Titles and defense years for the four Chemistry dissertations are also documented on the [Guenza laboratory publications page](https://guenzalab.uoregon.edu/publications/).

- Edward John Sambriski. **Theoretical Models for the Coarse-Graining of Polymeric Liquids.** Ph.D. dissertation, University of Oregon (2006).
- Ivan Lyubimov. **Theoretical Reconstruction of the Structure and Dynamics of Polymer Melts from their Coarse-Grained Description.** Ph.D. dissertation, University of Oregon (2012).
- Anthony Clark. **Properties of Effective Pair Potentials that Map Polymer Melts onto Liquids of Soft Colloid Chains.** Ph.D. dissertation, University of Oregon (2013).
- James Joseph McCarty. **Multiscale Modeling and Thermodynamic Consistency between Soft-Particle Representations of Macromolecular Liquids.** Ph.D. dissertation, University of Oregon (2013).
- David M. Ozog. **High Performance Computational Chemistry: Bridging Quantum Mechanics, Molecular Dynamics, and Coarse-Grained Models.** Ph.D. dissertation, Department of Computer and Information Science, University of Oregon (2017). Related dissertation on high-performance multiscale computational chemistry. [Institutional repository](https://hdl.handle.net/1794/22778).

## Continuing development and scientific attribution

IECG is an active research program. The theoretical framework and its original computational implementation continue to evolve within the Guenza research group at the University of Oregon. This bibliography will be updated as new scientific results and theoretical extensions become publicly available.

Researchers using IECG theory are requested to cite the original publications relevant to the theoretical developments employed in their work. Review articles provide useful overviews but do not replace citations to the original research papers. Researchers using the software are additionally requested to cite the specific software version used, following the citation information provided in the [README](README.md) and the corresponding archived release when available.

For software authorship and development history, see [AUTHORS.md](AUTHORS.md) and [CHANGELOG.md](CHANGELOG.md).

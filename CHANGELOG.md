# Changelog

Releases of the ηθDNA parameters and tools. Each release is a git tag `vX.Y.Z` of this repository: cite the release you used.

The parameter files carry the version of the model in their names (`etatheta-v1.0_*` for ηθDNA 1.0). A release that changes values without changing the model keeps the names, and files of different model versions are never mixed.

## [1.0.2] - 2026-12-13

Model: ηθDNA 1.0. The parameters, the tools and the topologies they build are identical to 1.0.1. DOI: [10.5281/zenodo.25166428](https://doi.org/10.5281/zenodo.25166428).

- Every source file starts with an authorship and license header: Pablo D. Dans and Gabriela da Rosa, GPL-3.0-or-later. The files ported in part from SIRAH Tools (`cg_backmap/nerf.py`, `cg_backmap/hydrogenate.py`, `cg_backmap/tools/extract_sirah_table.py`) also credit `sirah_vmdtk.tcl` (GPL-2.0-or-later).
- Comments are in English throughout.
- `CITATION.cff` lists the four authors of the paper (da Rosa, Grille, Roitberg, Dans) with their affiliations.
- `bioRxiv_v1.0.1/`: the supporting information of the preprint (CC BY-NC-ND 4.0).
- The download of the [web app](https://danslab.xyz/apps/etathetadna/) is this release.

## [1.0.1] - 2026-12-12

First release in this repository. Model: ηθDNA 1.0. License: GPL-3.0-or-later. DOI: [10.5281/zenodo.25112701](https://doi.org/10.5281/zenodo.25112701).

### Force field

- A·T Hoogsteen pair: its Lennard-Jones well depth is now on N7–N3 (types `D7`–`M3`). Release 1.0.0 put it on N6–C7 and N7–O4 (`D6`–`M7`, `D7`–`M4`), which are not Hoogsteen contacts. The Hoogsteen N6–O4 contact is the same type pair as the Watson–Crick one and keeps the Watson–Crick depth.
- Channel K⁺ (`KW4`) with thymine O2 (`M2`): Rmin 2.80 Å (it was 3.28 Å), the same as with guanine O6.
- The benchmark simulations of ηθDNA 1.0 used the 1.0.0 values. No benchmark structure has an interstrand A·T Hoogsteen pair.

### Parameter files

- Renamed `etatheta-v1.0_<role>`; the frcmod files are numbered in load order (`params/README.txt`).
- The two frcmod files whose terms the builder rewrites (cousin torsions, junction angles) were removed. The topologies are identical.

### Tools

- An NMR ensemble is read as its first model only (it used to give every strand once per model).
- New examples: a hairpin (1JVE, NMR) and a Holliday junction (1M6G), and CG frames of 1JVE and 1NQS for backmapping.
- The 1BNA build test checks the ion count against the salt rule, so it passes with AmberTools 26.

## [1.0.0] - 2026-11-20

ηθDNA 1.0, developed as v18 (v18T29 + 3pB + KW4/NW4). It was distributed through the [web app](https://danslab.xyz/apps/etathetadna/) and is not released in this repository.

[1.0.2]: https://github.com/MMBAI-Lab/eta-theta-DNA-public/tree/v1.0.2
[1.0.1]: https://github.com/MMBAI-Lab/eta-theta-DNA-public/tree/v1.0.1

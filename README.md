<p align="center">
  <img src="assets/etDNA_logo_transparent.png" alt="ηθDNA logo" width="350">
</p>

# ηθDNA: parameters and tools

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25112700.svg)](https://doi.org/10.5281/zenodo.25112700)

**ηθDNA** is a coarse-grained (CG) DNA force field with near-atomic resolution and explicit electrostatics, compatible with the [SIRAH](https://www.sirahff.com/) force field and the [AMBER](https://ambermd.org/) engine (`pmemd.cuda`). This repository distributes the **ηθDNA 1.0** parameters and the tools to build, simulate and backmap ηθDNA systems.

**Current release: 1.0.2** (model ηθDNA 1.0). See [Versions](#versions) and [How to cite](#how-to-cite).

> **Web app.** [ηθDNA model & tools](https://danslab.xyz/apps/etathetadna/) runs the mapping (AA → CG) and the backmapping (CG → AA) of these tools in the browser, for DNA. The steps that need AmberTools or SIRAH are handed over as small packages to run on your computer. AA = all-atom.

**Contents:** [The model](#the-model) · [Command line](#command-line) · [Documentation](#documentation) · [Versions](#versions) · [How to cite](#how-to-cite) · [License](#license) · [Third-party content](#third-party-content) · [References](#references) · [Authors and contact](#authors-and-contact)

## The model

ηθDNA uses the standard AMBER energy function, with no code changes, and three ingredients specific to DNA:

- **Backbone.** The backbone conformational energy is a 2D correction map (CMAP) per base, fitted to the experimental η–θ map of DNA. That map was mined from 3,862 X-ray structures of naked DNA and protein–DNA complexes at ≤ 2.5 Å.
- **Glycosidic torsion.** χ is refitted per base against PDB-mined populations, as a second CMAP over φ/χ that couples the orientation of the base (*anti*, *syn*, Z-type) to the backbone.
- **Base pairing.** Specific Lennard-Jones off-diagonal terms for Watson–Crick, Hoogsteen and sugar-edge contacts.

Together they reproduce canonical and non-canonical motifs: A/B-DNA, Z-DNA, G-quadruplexes, Holliday junctions, hairpins, nucleosomal and circular DNA. Water and ions are SIRAH's (WT4, NaW, KW, ClW), and proteins can be added with SIRAH's protein model.

The name comes from the two pseudo-torsions the all-atom backbone is contracted to (Duarte & Pyle, 1998), which play the role of φ/ψ for proteins:

- **η**: C4′(i−1)–P(i)–C4′(i)–P(i+1)
- **θ**: P(i)–C4′(i)–P(i+1)–C4′(i+1)

### Beads

Each nucleotide keeps its phosphorus, its C4′ and the heavy atoms of the base that carry its pairing and stacking: 7 beads for A, C and T, and 8 for G. They keep their positions, and each bead takes the atom's name with the base letter (the C4′ of guanine is `C4G`). The 5′-terminal nucleotide has no phosphate bead. Every bead has a mass of 280 amu, which allows a 20 fs time step.

Charges are those of the CG library (`params/etatheta-v1.0_dna.lib`): every nucleotide carries −1 on its P bead, and the beads on hydrogen-bond donors and acceptors carry partial charges that add up to zero within each base. Each bead is listed below as `name` type charge (e):

| Base (unit) | P | C4′ | N9 / N1 | Base |
|---|---|---|---|---|
| G (`DGX`) | `PG` PG −1.0 | `C4G` KG 0 | `N9G` NG 0 | `N7G` J7 −0.2 · `O6G` J6 −0.2 · `N1G` J1 +0.3 · `N2G` J2 +0.3 · `N3G` J3 −0.2 |
| A (`DAX`) | `PA` PA −1.0 | `C4A` KA 0 | `N9A` NA 0 | `N7A` D7 −0.2 · `N6A` D6 +0.2 · `N1A` D1 −0.2 · `N3A` D3 +0.2 |
| T (`DTX`) | `PT` PT −1.0 | `C4T` KT 0 | `N1T` NT 0 | `C7T` M7 0 · `O4T` M4 −0.2 · `N3T` M3 +0.4 · `O2T` M2 −0.2 |
| C (`DCX`) | `PC` PC −1.0 | `C4C` KC 0 | `N1C` NC 0 | `C5C` S5 0 · `N4C` S4 +0.4 · `N3C` S3 −0.2 · `O2C` S2 −0.2 |

### Residue names

| Residues | |
|---|---|
| `DGX DAX DTX DCX` | internal nucleotide |
| `GX5 AX5 TX5 CX5` | 5′ end of a strand (no phosphate) |
| `GX3 AX3 TX3 CX3` | 3′ end of a strand |
| `DG1 DA1 DT1 DC1` | "repeat" variant: the 2nd, 4th… of a run of identical internal bases. Its atom types differ, so that AMBER can tell apart the η and θ torsions of the run (`params/etatheta-v1.0_dna_repeat.lib`). |
| `KW4 NW4` | K⁺ and Na⁺ in a G-quadruplex channel (bare-ion radii towards the channel beads) |

### Force field (ηθDNA 1.0)

Version 1.0 is the model developed as v18 (v18T29 + 3pB + KW4/NW4). Release 1.0.1 fixed two Lennard-Jones pairs: the A·T Hoogsteen pair is N7–N3 (it was assigned to N6–C7 and N7–O4, which are not Hoogsteen contacts), and the channel K⁺ with thymine O2 has Rmin 2.80 Å (was 3.28). The benchmark simulations used the 1.0.0 values.

**Base pairing.** The well depth of the bead pairs that mimic hydrogen bonds is set for each kind of pair, with Rmin at the sum of the bead radii (3.2–3.4 Å). The order was chosen on qualitative grounds and has not been calibrated against thermodynamic data.

| Pair | Contacts | ε (kcal/mol) |
|---|---|---|
| C·G Watson–Crick | N4–O6, N3–N1, O2–N2 | 0.975 |
| A·T Watson–Crick | N6–O4, N1–N3 | 0.866 |
| A·T Hoogsteen | N7–N3 (N6–O4 shares the Watson–Crick depth) | 0.837 |
| G·T wobble | O6–N3, N1–O2 | 0.775 |
| G·A sugar edge | N2–N3 | 0.707 |
| G·G Hoogsteen (G-tetrads) | N1–O6, N2–N7 | 0.671 |
| A·A sugar edge | N3–N3 | 0.671 |

The interactions of DNA beads with SIRAH proteins, ions and water use the SIRAH parameters.

**The topology.** On top of the tleap topology, the build applies, in this order:

1. CMAP η/θ per base, and CMAP φ/χ per base; the proper torsions on the central P–K and K–N bonds are set to zero.
2. Junction angles K–N–base, N–K–P and K–P–K at k = 20.
3. Guanine: P–K–N / N–K–P(i+1) angles and the C4′–N9–N3 / C4′–N9–N7 angles of its glycosidic junction ("kn5").
4. C4′ chirality improper P(i)–N–K–P(i+1).
5. Z typing, from the input geometry: a *syn* G with a Z backbone, and the C next to it, get the Z values of their junction angles and the Z-specific η/θ grids.
6. "3pB" torsions base(i)–N(i)–K(i)–P(i+1), except on Z-typed nucleotides.

**Solvent and protocol.** The water is SIRAH's WT4, with NaCl 0.15 M on top of neutralization by default, and particle mesh Ewald electrostatics. A G-quadruplex always gets channel cations: KW4 and NW4 are SIRAH's K⁺ and Na⁺ with bare-ion radii towards the channel beads (cation–O6 at 2.80 Å for K⁺ and 2.50 Å for Na⁺). Production runs carry a flat-bottom restraint on the Watson–Crick H-bonds of the terminal base pairs.

### Parameter files

`params/README.txt` lists every file in load order.

| File | Contents |
|---|---|
| `params/etatheta-v1.0_dna.lib` | CG nucleotides: internal (`DGX`…), 5′ (`GX5`…), 3′ (`GX3`…), modified C |
| `params/etatheta-v1.0_dna_repeat.lib` | "repeat" variants `DA1/DC1/DG1/DT1` (runs of identical internal bases) |
| `params/etatheta-v1.0_ions_g4.lib` | G-quadruplex channel cations `KW4` (K⁺) and `NW4` (Na⁺) |
| `params/frcmod/1_etatheta-v1.0_base.dat` … `6_etatheta-v1.0_ions_g4.frcmod` | the frcmod stack, loaded in this order after SIRAH's own files: base force field, the bonded terms of the repeat variants (A/T, G/C) and their junctions, the off-diagonal Lennard-Jones pairing terms, and the channel cations |
| `params/cmap/etatheta-v1.0_cmap_{A,C,G,T}.dat` | CMAP η/θ per base (24 × 24 grids, injected after tleap) |
| `params/cmap/etatheta-v1.0_cmap_{GZ,CZ}.dat` | the same for Z-typed G and C |
| `params/cmap/etatheta-v1.0_chi_{A,C,G,T}.dat` | CMAP φ/χ per base |
| `params/run_md.sh` | resume-safe runner of the ηθDNA 1.0 protocol (copied next to every build) |
| `params/backmap_dna.json` | backmapping recipe of the ηθDNA beads (B, A, *syn* and Z templates, channel cations) |
| `params/backmap_sirah.json` | SIRAH's protein and water backmapping recipe |

> **The topology is not just tleap plus these files.** The build applies the CMAPs, the junction angles, kn5, the C4′ improper, the Z typing and the 3pB torsions to the prmtop (`cg_dna/topology.py`, `cg_dna/cmap.py`). Build systems with `build_dna.py` or `build_dna_protein.py`.

### Backmapping

The CG beads give the base atoms, C4′ and P of every nucleotide. The rest of the sugar and backbone is placed by internal coordinates (NeRF) from a template. Each nucleotide is built with every template and keeps the one that best fits the beads it does not copy. G-quadruplex channel cations come back as K⁺/Na⁺; water and bulk ions are not reconstructed. `backmap_dna.py` also rebuilds SIRAH proteins with SIRAH's own recipe, then adds hydrogens and runs a short vacuum minimization.

| Template | Conformation | Source | χ G | χ A | χ T | χ C |
|---|---|---|---|---|---|---|
| B | *anti*, C2′-endo | 1BNA, B-DNA (default) | −111° | −126° | −127° | −135° |
| A | *anti*, C3′-endo | 116D, A-DNA | −167° | −164° | −155° | −167° |
| syn | *syn* G, C2′-endo (*anti* → *syn* step of a G-tract) | 1JPQ, G-quadruplex | 65° | — | — | — |
| Z | *syn* purine C3′-endo / *anti* pyrimidine, Z backbone | 181D, Z-DNA | 65° | 61° | −152° | −156° |

### Known limitations

- **Z-DNA is assigned from the input structure.** The model keeps Z-DNA present at the start, but it does not describe the B–Z transition or the salt dependence of the Z form, and it stretches Z duplexes along their axis by about 20%.
- **Base pairs are less persistent** than in atomistic simulations or in the native SIRAH model, mainly outside the B form: 23–49% of the internal pairs are open at any time in A-DNA, junctions and Z-DNA, against 4% in B-DNA. The pairing well depths have not been calibrated against melting or hybridization data.
- **The B duplex is slightly compact and undertwisted.** A and B forms are selected by the environment, not by an internal degree of freedom, since the sugar is a single bead.
- **G-quadruplexes.** The tetrads are expanded by about 1.3 Å in their Hoogsteen distances. The channel cations must be placed at the start (the builder does it), and those at the outer sites are not retained.
- **Explicit solvent only.** In implicit solvent (generalized Born) the internal base pairs are lost.
- **Not yet evaluated:** persistence length, torsional rigidity, melting temperatures, and simulations with divalent cations or modified bases. The residue library defines 5-methyl- and 5-hydroxymethyl-cytosine, but they have not been validated.

## Command line

The tools run from a terminal, with the steps that need AmberTools and SIRAH (the topology, the simulation, the hydrogens of a backmapped trajectory) and without the browser's limits. The web app runs the same mapping and backmapping code. The tools are written by Pablo D. Dans and Gabriela da Rosa and distributed under GPL-3.0-or-later ([License](#license)); every source file says so in its header.

| Path | |
|---|---|
| `build_dna.py` | builds an AMBER-ready ηθDNA system from an all-atom PDB of DNA |
| `build_dna_protein.py` | the same for a DNA–protein complex (SIRAH protein) |
| `backmap_dna.py` | recovers an all-atom trajectory from a finished CG run |
| `cg_dna/`, `cg_backmap/` | the Python packages behind them |
| `params/` | the ηθDNA 1.0 parameters ([Parameter files](#parameter-files)) |
| `examples/` | inputs: B-DNA 1BNA, A-DNA 116D, Z-DNA 181D and 4OCB (CG), G-quadruplexes 1JPQ and 1KF1, hairpin 1JVE (NMR), Holliday junction 1M6G, a DNA–protein complex (7X7Q, truncated); `cg_frames/`: CG frames to backmap |
| `tests/` | the test suite (pytest) |
| `VERSION` | the release |

### Requirements

| | |
|---|---|
| **Python 3.8 or later** with NumPy and ParmEd | every tool |
| **[AMBER](https://ambermd.org/)Tools** | tleap (build, hydrogens), cpptraj (frames of a trajectory), sander (backmap minimization); pmemd or pmemd.cuda for the simulations |
| **[SIRAH](https://www.sirahff.com/)** (`--sirah-dir` or `SIRAH_HOME`) | `build_dna.py` and `build_dna_protein.py`: water, ions and, for complexes, the protein |
| **pdb2pqr** and **perl** | `build_dna_protein.py` only (protonation states of the protein, SIRAH's `cgconv.pl`) |

### Install

```bash
git clone https://github.com/MMBAI-Lab/eta-theta-DNA-public.git
cd eta-theta-DNA-public
git checkout v1.0.2                     # the release you use and cite
python -m venv .venv && .venv/bin/pip install -r requirements.txt   # numpy, parmed, pdb2pqr
export SIRAH_HOME=/path/to/sirah        # SIRAH (www.sirahff.com), not bundled
# AmberTools on PATH: tleap and cpptraj to build and backmap, sander for the backmap minimization,
# pmemd / pmemd.cuda to run the simulations (run_md.sh)
.venv/bin/pip install -r requirements-dev.txt && .venv/bin/python -m pytest tests   # optional check
```

AmberTools' own Python (`amber.python`) has NumPy and ParmEd and can run the tools as well. The full builds of the test suite run only with tleap on the PATH and `SIRAH_HOME` set.

### Quick start

```bash
python build_dna.py examples/1bna.pdb -o out/1bna/1bna             # map + topology + decks + run_md.sh
bash out/1bna/run_md.sh 1bna                                       # EM -> EQ -> 10 x 100 ns, resume-safe
python backmap_dna.py out/1bna/1bna.prmtop out/1bna -o out/1bna_aa/1bna --n-frames 50
python build_dna.py examples/4ocb_CG.pdb --cg-input --salt 3.0 -o out/4ocb/4ocb   # Z-DNA from a CG PDB
python build_dna_protein.py complex.pdb -o out/complex/complex     # DNA + SIRAH protein
```

One system per output directory: the deck names are fixed, and rebuilding into a directory removes the decks and `disang.rst` the new build does not write. `out/<name>/` receives `<name>.prmtop`, `<name>.inpcrd`, the decks, `disang.rst`, `run_md.sh` and `build_summary.json` (what was typed, placed and added); the intermediate files go to `out/<name>/build/`.

Run several replicas per system (3 or more): single-replica results on G-quadruplex tetrads and Holliday junctions vary more than the differences between parameter sets.

### Options

<!-- BEGIN cli: made by dev-io scripts/export_public.py from the tools' own parsers; do not edit -->
#### `build_dna.py`

Build an AMBER-ready ηθDNA 1.0 CG system from an all-atom, DNA-only PDB.

```text
build_dna.py [-h] [--cg-input] -o PREFIX [--sirah-dir SIRAH_DIR] [--salt M] [--cation {NaW,KW}] [--no-ztype] [--g4-cation {KW4,NW4}] [--g4-site {between,plane}] [--g4-tips] [--no-g4-cations] [--ring-bond RES.ATOM:RES.ATOM] [--no-end-restraint] [--no-decks] [--tleap-bin TLEAP_BIN] input_pdb
```

| Option | Default | Description |
|---|---|---|
| `input_pdb` |  | all-atom PDB, DNA only (protein chains are skipped -- see build_dna_protein.py) |
| `--cg-input` |  | input_pdb is already a CG PDB (ηθDNA bead names, e.g. from convert_dna.py) |

#### `build_dna_protein.py`

Build an AMBER-ready ηθDNA 1.0 + SIRAH-protein CG system from one all-atom PDB of a DNA-protein complex.

```text
build_dna_protein.py [-h] [--cg-input] [--ph PH] [--pdb2pqr-bin PDB2PQR_BIN] -o PREFIX [--sirah-dir SIRAH_DIR] [--salt M] [--cation {NaW,KW}] [--no-ztype] [--g4-cation {KW4,NW4}] [--g4-site {between,plane}] [--g4-tips] [--no-g4-cations] [--ring-bond RES.ATOM:RES.ATOM] [--no-end-restraint] [--no-decks] [--tleap-bin TLEAP_BIN] input_pdb
```

| Option | Default | Description |
|---|---|---|
| `input_pdb` |  | all-atom PDB containing both DNA and protein chains |
| `--cg-input` |  | input_pdb is already a combined CG PDB (SIRAH protein + ηθDNA beads) |
| `--ph PH` | `7.0` | pH for the PROPKA protonation states (default 7.0) |
| `--pdb2pqr-bin PDB2PQR_BIN` | `pdb2pqr` | pdb2pqr executable (default: pdb2pqr) |

#### Options of both builders

| Option | Default | Description |
|---|---|---|
| `-o, --out PREFIX` (required) |  | output prefix, e.g. out/1bna/1bna (one system per directory) |
| `--sirah-dir SIRAH_DIR` |  | path to a local SIRAH install (or set $SIRAH_HOME) |
| `--salt M` | `0.15` | salt concentration on top of neutralization, SIRAH rule (default 0.15; 0 = neutralize only; the Z-DNA benchmark used 3.0) |
| `--cation {NaW,KW}` | `NaW` | bulk cation for neutralization and salt: NaW (NaCl, default) or KW (KCl) |
| `--no-ztype` |  | do not apply the Z typing (Z-DNA G/C detected in the input keep the B parameters) |
| `--g4-cation {KW4,NW4}` | `KW4` | G4 channel cation placed when the input has none in the channel (default KW4 = K+) |
| `--g4-site {between,plane}` | `between` | G4 cation sites: between tetrads (K+, default) or in the tetrad planes (Na+, use with NW4) |
| `--g4-tips` |  | also place a cation outside each outer tetrad |
| `--no-g4-cations` |  | stop instead of placing channel cations when tetrads are found |
| `--ring-bond RES.ATOM:RES.ATOM` |  | extra bond for tleap, e.g. 182.C4G:1.PA to close a circular strand (repeat per strand) Repeatable. |
| `--no-end-restraint` |  | no WC distance restraint on the terminal pairs |
| `--no-decks` |  | only the topology and coordinates, no decks or run_md.sh |
| `--tleap-bin TLEAP_BIN` | `tleap` | tleap executable (default: tleap) |

#### `backmap_dna.py`

Recover an all-atom trajectory from a finished ηθDNA CG MD run (model 1.0 or the v17 development model; DNA-only or DNA+protein/SIRAH) -- the reverse of build_dna.py / build_dna_protein.py.

```text
backmap_dna.py [-h] [--traj NC [NC ...]] -o PREFIX [--n-frames N_FRAMES] [--jobs JOBS] [--resolvate] [--keep-scratch] [--allow-unmapped] [--no-conformers] [--maxcyc MAXCYC] [--ncyc NCYC] [--cutoff CUTOFF] [--tleap-bin TLEAP_BIN] [--sander-bin SANDER_BIN] [--cpptraj-bin CPPTRAJ_BIN] cg_prmtop [traj_dir]
```

| Option | Default | Description |
|---|---|---|
| `cg_prmtop` |  | the finished CG run's prmtop |
| `traj_dir` |  | directory containing md.nc, md2.nc, ... chunks (mutually exclusive with --traj) |
| `--traj NC [NC ...]` |  | explicit trajectory chunk file(s), in order, instead of traj_dir |
| `-o, --out PREFIX` (required) |  | output path prefix, e.g. out/1bna_backmap |
| `--n-frames N_FRAMES` | `50` | number of evenly-spaced frames to backmap (default: 50) |
| `--jobs JOBS` | `1` | parallel frames (each runs its own tleap+sander); default: 1 (serial) |
| `--resolvate` |  | also re-solvate frame 0's structure with explicit water |
| `--keep-scratch` |  | keep the per-frame scratch directory instead of deleting it |
| `--allow-unmapped` |  | drop (with a warning) any CG residue type with no backmap recipe, instead of failing |
| `--no-conformers` |  | build every nucleotide with the B template (1BNA) instead of picking B/A/syn/Z per nucleotide |
| `--maxcyc MAXCYC` | `150` | sander minimization: total steps (default: 150, matches SIRAH's own default) |
| `--ncyc NCYC` | `100` | sander minimization: steepest-descent steps before switching to conjugate-gradient (default: 100) |
| `--cutoff CUTOFF` | `12.0` | sander minimization: electrostatic cutoff in Angstrom (default: 12.0) |
| `--tleap-bin TLEAP_BIN` | `tleap` | tleap executable (default: tleap) |
| `--sander-bin SANDER_BIN` | `sander` | sander executable (default: sander) |
| `--cpptraj-bin CPPTRAJ_BIN` | `cpptraj` | cpptraj executable (default: cpptraj) |

#### `run_md.sh`

```text
ηθDNA 1.0: runs one replica of a system built by build_dna.py / build_dna_protein.py, up to TARGET_NS of production.
Resume-safe: re-launch it and it continues from the last finished stage.

  bash run_md.sh <name> [TARGET_NS=1000]       (run from anywhere; works in the directory of this script)

DNA (decks em/eq/md/md2): EM on CPU with the solute restrained -> [compaction if dens_WT4.in exists, high salt;
  a warning in run_md.log if the volume has not settled after 40 x 50 ps]
  -> EQ 750 ps NPT with a 0->100->298 K ramp -> production in 100 ns chunks (md, md2, md3, ...).
DNA-protein (decks em1/em2/eq1/eq2/md/md2): em1 (backbone restrained) and em2 (whole solute) on CPU
  -> eq1 5 ns (ramp to 300 K, solute restrained) -> eq2 25 ns (backbone, wt 0.24) -> production in 100 ns chunks.
The EM runs on CPU (pmemd; sander if pmemd fails): on pmemd.cuda an ion placed next to a base can overflow the
energy accumulator (-8.59e9) and leave the minimizer in a false minimum.

Environment: AMBER on PATH (or AMBERHOME, or /opt/amber24, /opt/amber22).
  WAIT_GPU=1 (default) waits until no other compute process uses the GPU before each GPU stage, so two runs never
  share it. Set WAIT_GPU=0 on a cluster that assigns GPUs for you.
```

#### Python API

```python
build_dna.build(input_pdb, out_prefix, sirah_dir, cg_input=False, **kw)
build_dna_protein.build(input_pdb, out_prefix, sirah_dir, cg_input=False, ph=7.0, pdb2pqr_bin='pdb2pqr', **kw)
cg_dna.build.build_system(cg_pdb, out_prefix, sirah_dir, protein=False, source_pdb=None, bonds=(), cation='NaW', salt=0.15, ztype=True, g4_ion='KW4', g4_site='between', g4_tips=False, g4_place=True, end_restraint=True, write_decks=True, tleap_bin='tleap', verbose=True)
cg_dna.convert_dna.convert(input_pdb, output_pdb)
    # Convert an all-atom PDB to a CG-DNA PDB. Any non-DNA chain (protein,
    # water, ions, ...) is silently dropped -- see convert_protein.py for the
    # DNA+protein pipeline.
backmap_dna.backmap(cg_prmtop, out_prefix, traj_dir=None, traj_files=None, n_frames=50, tleap_bin='tleap', sander_bin='sander', cpptraj_bin='cpptraj', jobs=1, resolvate_output=False, keep_scratch=False, allow_unmapped=False, conformers=True, maxcyc=150, ncyc=100, cutoff=12.0, verbose=True)
```
<!-- END cli -->

## Documentation

### What runs where

| | |
|---|---|
| **Web app** ([danslab.xyz/apps/etathetadna](https://danslab.xyz/apps/etathetadna/)) | DNA only: AA → CG mapping, G-quadruplex channel cations, heavy-atom backmapping (DNA and channel cations), reading AMBER trajectories. Files are read on your computer and never sent anywhere. |
| **Command line** (this repository) | the CG topology (tleap + SIRAH + the ηθDNA parameters), the simulation, the hydrogens and minimization of backmapped frames (tleap + sander), re-solvation, and everything with proteins: `build_dna_protein.py` and `backmap_dna.py` |

### Tutorial: from a crystal to a CG simulation and back

In a terminal:

1. `python build_dna.py examples/1bna.pdb -o out/1bna/1bna` maps the crystal to ηθDNA, places it in WT4 water with NaCl 0.15 M, and writes the topology, the AMBER decks and `run_md.sh`.
2. `bash out/1bna/run_md.sh 1bna` runs the minimization, the equilibration and the production in 100 ns chunks (`md.nc`, `md2.nc`, …). Launched again, it resumes where it stopped.
3. `python backmap_dna.py out/1bna/1bna.prmtop out/1bna -o out/1bna_aa/1bna --n-frames 50` rebuilds 50 evenly spaced frames in all-atom detail, with hydrogens and a short minimization, as one prmtop and one NetCDF trajectory.

In the [web app](https://danslab.xyz/apps/etathetadna/):

1. In **Map**, press the **1BNA** example, then **Map to ηθDNA**. The beads appear over the crystal; the strands, the net charge and any issue are listed under it.
2. **Download build package**. On a computer with AmberTools and SIRAH, unzip it and run `bash 1bna/build.sh`: it writes the topology, the AMBER decks and `run_md.sh`.
3. Run the simulation with `bash 1bna/run_md.sh 1bna` (it resumes where it stopped).
4. In **Backmap**, choose **prmtop + coordinates** and give it `1bna.prmtop` and `md.nc`. Pick how many frames, press **Backmap**, and download the AA PDB, or the package that adds the hydrogens.

### Mapping: AA → CG

- Input: a PDB with DNA in `ATOM` records (DA/DC/DG/DT). Each chain becomes a strand; a TER record also ends one. Of an NMR ensemble, the first model is read. Modified nucleotides (`HETATM`, e.g. 5-bromo-dU) are not mapped and break the strand: rename them to the parent base first.
- G-quadruplexes: tetrads are found by their Hoogsteen pairs; the channel gets one cation per site (between tetrads by default, `--g4-site plane` for Na⁺) unless the input already has K⁺/Na⁺ in it.
- Z-DNA: the Z typing is decided from the input geometry (`--no-ztype` to turn it off).
- Protein–DNA complexes: `build_dna.py` maps the DNA only. Build complexes with `build_dna_protein.py` (pdb2pqr protonation and SIRAH's `cgconv.pl` for the protein).
- Circular DNA: close each strand with `--ring-bond`.
- An input that is already CG (ηθDNA bead names) is read with `--cg-input`.

### Backmapping: CG → AA

- Input: the CG topology of the run and its AMBER NetCDF trajectory chunks (`md.nc`, `md2.nc`, …, as `run_md.sh` names them), or `--traj` with explicit files. `--n-frames` picks that many evenly spaced frames across the whole run. The web app also takes a restart (`.rst7`/`.inpcrd`), a PDB in the same atom order, or a CG PDB with one `MODEL` per frame.
- Output of `backmap_dna.py`: one `<prefix>.prmtop` and one `<prefix>.nc` with the DNA, the protein and the channel cations, hydrogens added and minimized (150 steps in vacuum, as SIRAH's own tool). `--resolvate` re-solvates frame 0 with explicit TIP3P water; `--jobs N` minimizes N frames in parallel.
- The protonation state of a SIRAH protein (HID/HIE/HIP, …) cannot be recovered from its CG beads: tleap assigns its defaults when it adds hydrogens.
- Output of the web app: one PDB with the heavy atoms of every frame (DNA and channel cations; SIRAH protein residues are skipped), and the template each nucleotide took. The hydrogenation package runs the same hydrogens and minimization as `backmap_dna.py`.

### Limits of the web app

- Up to 100 frames per backmap run, and files that fit in the browser's memory (the trajectory is read frame by frame).
- DNA only: complexes with proteins are mapped and backmapped with the scripts, in a terminal.
- Backmapped frames have heavy atoms only, unminimized: they are a starting point for the hydrogenation package or for your own minimization.

## Versions

Each release is a git tag `vX.Y.Z` of this repository, archived on [Zenodo](https://doi.org/10.5281/zenodo.25112700) with a DOI of its own, and [CHANGELOG.md](CHANGELOG.md) lists what changed. The parameter files carry the version of the model in their names (`etatheta-v1.0_*`); files of different model versions are never mixed.

| Release | Model | Date | DOI | |
|---|---|---|---|---|
| 1.0.2 | ηθDNA 1.0 | 2026-12-13 | [10.5281/zenodo.25166428](https://doi.org/10.5281/zenodo.25166428) | authorship and license header in every source file; comments in English; parameters and tools identical to 1.0.1 |
| 1.0.1 | ηθDNA 1.0 | 2026-12-12 | [10.5281/zenodo.25112701](https://doi.org/10.5281/zenodo.25112701) | A·T Hoogsteen pair on N7–N3; K⁺ (KW4) to thymine O2 at 2.80 Å; files renamed `etatheta-v1.0_<role>` |
| 1.0.0 | ηθDNA 1.0 | 2026-11-20 | | first version, distributed through the web app; used in the benchmark simulations |

## How to cite

A manuscript describing ηθDNA is in preparation. Until it is published, please cite the release of this repository you used, by its DOI ([Versions](#versions)), and da Rosa *et al.* (2024):

- da Rosa, G.; Grille, L.; Roitberg, A. E.; Dans, P. D. ηθDNA: a coarse-grained DNA force field for AMBER and SIRAH (parameters and tools), version 1.0.2. Zenodo, **2026**. [doi:10.5281/zenodo.25166428](https://doi.org/10.5281/zenodo.25166428)
- da Rosa, G.; Grille, L.; Dans, P. D. Ramachandran-like Conformational Space for DNA. *J. Chem. Inf. Model.* **2024**, 64 (21), 8339–8348. [doi:10.1021/acs.jcim.4c01294](https://doi.org/10.1021/acs.jcim.4c01294)

[10.5281/zenodo.25112700](https://doi.org/10.5281/zenodo.25112700) is the DOI of all the versions together, and always resolves to the latest. `CITATION.cff` (**Cite this repository** on GitHub) has the same reference.

ηθDNA runs with SIRAH's water, ions and proteins: please cite SIRAH as well ([References](#references)).

## License

Copyright © 2026 the ηθDNA authors ([Authors and contact](#authors-and-contact)).

The ηθDNA parameters and tools are free software: you can redistribute them and/or modify them under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version ([LICENSE](LICENSE), SPDX `GPL-3.0-or-later`). They are distributed in the hope that they will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.

The preprint material in `bioRxiv_v1.0.1/` is distributed under [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/), as on bioRxiv; the GPL applies to the parameters and tools.

## Third-party content

- `params/frcmod/5_etatheta-v1.0_pairing_lj.frcmod` includes, below the ηθDNA pairing terms, the `LJEDIT` lines of `LJoff_sirah_modified.frcmod`, distributed with SIRAH (without its lipid lines).
- `params/backmap_sirah.json` is SIRAH's protein and water backmapping recipe, ported from SIRAH Tools' `sirah_vmdtk.tcl` (GPL-2.0-or-later), and `cg_backmap` ports its NeRF reconstruction to NumPy.
- SIRAH itself is not included: get it from [www.sirahff.com](https://www.sirahff.com/).
- The structures in `examples/` are entries of the [Protein Data Bank](https://www.rcsb.org/); the files in `examples/cg_frames/` are frames of ηθDNA simulations.

## References

- da Rosa, G.; Grille, L.; Dans, P. D. Ramachandran-like Conformational Space for DNA. *J. Chem. Inf. Model.* 2024, 64, 8339–8348. [doi:10.1021/acs.jcim.4c01294](https://doi.org/10.1021/acs.jcim.4c01294). The experimental η–θ map of DNA and its catalogue of conformational basins, which ηθDNA is fitted to reproduce.
- Grille, L.; Gallego, D.; Darré, L.; da Rosa, G.; Battistini, F.; Orozco, M.; Dans, P. D. The Pseudotorsional Space of RNA. *RNA* 2023, 29, 1896–1909. [doi:10.1261/rna.079821.123](https://doi.org/10.1261/rna.079821.123)
- Duarte, C. M.; Pyle, A. M. Stepping through an RNA Structure: A Novel Approach to Conformational Analysis. *J. Mol. Biol.* 1998, 284, 1465–1478. [doi:10.1006/jmbi.1998.2233](https://doi.org/10.1006/jmbi.1998.2233)
- SIRAH DNA: Dans, P. D.; Zeida, A.; Machado, M. R.; Pantano, S. A Coarse Grained Model for Atomic-Detailed DNA Simulations with Explicit Electrostatics. *J. Chem. Theory Comput.* 2010, 6, 1711–1725. [doi:10.1021/ct900653p](https://doi.org/10.1021/ct900653p)
- SIRAH WT4 water: Darré, L.; Machado, M. R.; Dans, P. D.; Herrera, F. E.; Pantano, S. Another Coarse Grain Model for Aqueous Solvation: WAT FOUR? *J. Chem. Theory Comput.* 2010, 6, 3793–3807. [doi:10.1021/ct100379f](https://doi.org/10.1021/ct100379f)
- SIRAH 2.0: Machado, M. R.; Barrera, E. E.; Klein, F.; Sóñora, M.; Silva, S.; Pantano, S. The SIRAH 2.0 Force Field: Altius, Fortius, Citius. *J. Chem. Theory Comput.* 2019, 15, 2719–2733. [doi:10.1021/acs.jctc.9b00006](https://doi.org/10.1021/acs.jctc.9b00006)
- SIRAH Tools: Machado, M. R.; Pantano, S. SIRAH Tools: Mapping, Backmapping and Visualization of Coarse-Grained Models. *Bioinformatics* 2016, 32, 1568–1570. [doi:10.1093/bioinformatics/btw020](https://doi.org/10.1093/bioinformatics/btw020)

## Authors and contact

Gabriela da Rosa<sup>1,2,3</sup>, Leandro Grille<sup>1</sup>, Adrián E. Roitberg<sup>4</sup> and Pablo D. Dans<sup>1,5,\*</sup>

1. [Molecular Modeling, Bioinformatics & AI (MMBAI)](https://danslab.xyz/), Department of Biological Sciences, CENUR Litoral Norte, Universidad de la República, Salto, Uruguay.
2. Unidad Asociada de Microbiología, Instituto de Química Biológica, Facultad de Ciencias, Universidad de la República, Montevideo, Uruguay.
3. Área Microbiología, DEPBIO, Facultad de Química, Universidad de la República, Montevideo, Uruguay.
4. Department of Chemistry, University of Florida, Gainesville, Florida, United States.
5. Bioinformatics Unit, Institut Pasteur de Montevideo, Montevideo, Uruguay.

\* Corresponding author.

Contact: [danslab.xyz/contact](https://danslab.xyz/contact/). Questions and bug reports: [issues](https://github.com/MMBAI-Lab/eta-theta-DNA-public/issues) of this repository.

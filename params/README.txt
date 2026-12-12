ηθDNA 1.0 parameters (ηθDNA tools 1.0.1; v18 in the development history).

Changes since the 1.0.0 release: the A-T Hoogsteen LJ pair is N7-N3 (D7-M3; it was D6-M7 and
D7-M4), and the channel K+ (KW4) with thymine O2 has Rmin 2.80 A (was 3.28). The files were
renamed etatheta-v1.0_<role>, and the two frcmod files that the build overwrites (cousin
torsions, junction angles) were dropped, with identical topologies.

Residue libraries (tleap loadoff):
  etatheta-v1.0_dna.lib          CG nucleotides: internal (DGX...), 5' (GX5...), 3' (GX3...), modified C
  etatheta-v1.0_dna_repeat.lib   'repeat' variants DA1/DC1/DG1/DT1 (runs of identical internal bases)
  etatheta-v1.0_ions_g4.lib      G-quadruplex channel cations KW4 (K+) and NW4 (Na+)

frcmod/, loaded in this order after SIRAH's own files (cg_dna/paths.py, FRCMOD_ROLES):
  1_etatheta-v1.0_base.dat                     base force field (PG vdW fix, eta/theta and cousins at 0)
  2_etatheta-v1.0_repeat_at.dat                A/T "repeat"-variant bonded terms
  3_etatheta-v1.0_repeat_gc.dat                G/C "repeat"-variant bonded terms
  4_etatheta-v1.0_repeat_junctions.frcmod      bonds and angles for canonical/repeat type combinations
  5_etatheta-v1.0_pairing_lj.frcmod            off-diagonal LJ: WC/Hoogsteen/sugar-edge pairing strengths
  6_etatheta-v1.0_ions_g4.frcmod               G4 channel cations KW4/NW4 (bare-ion radii towards the channel beads)

cmap/ (injected after tleap by cg_dna/cmap.py; 24 x 24 grids):
  etatheta-v1.0_cmap_{A,C,G,T}.dat   CMAP eta/theta per base
  etatheta-v1.0_cmap_{GZ,CZ}.dat     the same for Z-typed G and C
  etatheta-v1.0_chi_{A,C,G,T}.dat    CMAP phi/chi per base

run_md.sh             resume-safe runner of the ηθDNA 1.0 protocol (copied next to every build)
backmap_dna.json      backmapping recipe of the ηθDNA beads (B, A, syn and Z templates, channel cations)
backmap_sirah.json    SIRAH's protein/water backmapping recipe

The topology is not just tleap + these files: the build applies the junction angles, kn5,
the C4' improper, the Z typing and the 3pB torsions to the prmtop (cg_dna/topology.py).
Build systems with build_dna.py / build_dna_protein.py (etathetadna-tools.zip).

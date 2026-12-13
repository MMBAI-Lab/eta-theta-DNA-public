# ηθDNA tools (https://github.com/MMBAI-Lab/eta-theta-DNA-public)
# Authors: Pablo D. Dans and Gabriela da Rosa
# Copyright (C) 2026 Pablo D. Dans and Gabriela da Rosa
# SPDX-License-Identifier: GPL-3.0-or-later

"""Resolve bundled parameter file paths and the user's SIRAH installation.

SIRAH (http://www.sirahff.com) is a third-party force field and is
deliberately NOT bundled in this repo -- point --sirah-dir (or the
SIRAH_HOME environment variable) at your own SIRAH install, the same way
the AMBER binaries themselves are an external dependency you install
separately.
"""
import os

# This file lives at <repo_root>/cg_dna/paths.py.
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PARAMS_DIR = os.path.join(REPO_ROOT, "params")

# Every parameter file carries the model version in its name,
# "etatheta-v<PARAMS_VERSION>_<role>": a new version is a full new set of
# files next to the old one, and switching sets is this one line.
PARAMS_VERSION = "1.0"
PARAMS_TAG = f"etatheta-v{PARAMS_VERSION}"

DNA_VF_LIB = os.path.join(PARAMS_DIR, f"{PARAMS_TAG}_dna.lib")
REPEAT_LIB = os.path.join(PARAMS_DIR, f"{PARAMS_TAG}_dna_repeat.lib")
CATIONS_G4_LIB = os.path.join(PARAMS_DIR, f"{PARAMS_TAG}_ions_g4.lib")
FRCMOD_DIR = os.path.join(PARAMS_DIR, "frcmod")
CMAP_DIR = os.path.join(PARAMS_DIR, "cmap")
RUN_SCRIPT = os.path.join(PARAMS_DIR, "run_md.sh")

# Loaded via `loadamberparams` in exactly this order (a later file overrides
# an earlier one); the file name is "<n>_<PARAMS_TAG>_<role>", n = position
# in this list. ions_g4 only defines the G4 channel cations KW4/NW4 and their
# pairs: it changes nothing in systems without them.
FRCMOD_ROLES = [
    "base.dat",                    # base force field (PG vdW fix, eta/theta and cousins at 0)
    "repeat_at.dat",               # A/T "repeat"-variant bonded terms
    "repeat_gc.dat",               # G/C "repeat"-variant bonded terms
    "repeat_junctions.frcmod",     # bonds and angles for canonical/repeat type combinations
    "pairing_lj.frcmod",           # off-diagonal LJ: WC/Hoogsteen/sugar-edge pairing strengths
    "ions_g4.frcmod",              # G4 channel cations KW4/NW4 (bare-ion radii towards the channel beads)
]
FRCMOD_FILES = [f"{i}_{PARAMS_TAG}_{role}" for i, role in enumerate(FRCMOD_ROLES, 1)]

CMAP_BASES = ["A", "C", "G", "T"]
CMAP_ET_GRIDS = CMAP_BASES + ["GZ", "CZ"]   # GZ/CZ: Z-typed G and C


def frcmod_paths():
    return [os.path.join(FRCMOD_DIR, name) for name in FRCMOD_FILES]


def etatheta_grid_path(key):
    """key: A, C, G, T, GZ or CZ."""
    return os.path.join(CMAP_DIR, f"{PARAMS_TAG}_cmap_{key}.dat")


def chi_grid_path(base):
    return os.path.join(CMAP_DIR, f"{PARAMS_TAG}_chi_{base}.dat")


def resolve_sirah_dir(cli_value=None):
    """--sirah-dir flag takes priority; falls back to the SIRAH_HOME
    environment variable. Raises a clear error if neither is set/valid,
    since nothing downstream can proceed without SIRAH's water/ion (and,
    for the DNA+protein module, protein) force field files."""
    sirah_dir = cli_value or os.environ.get("SIRAH_HOME")
    if not sirah_dir:
        raise SystemExit(
            "No SIRAH installation given. Pass --sirah-dir /path/to/sirah "
            "or set the SIRAH_HOME environment variable. Get SIRAH from "
            "http://www.sirahff.com -- it is not bundled in this repo."
        )
    sirah_dir = os.path.abspath(sirah_dir)
    leaprc = os.path.join(sirah_dir, "leaprc.sirah")
    if not os.path.isfile(leaprc):
        raise SystemExit(
            f"'{sirah_dir}' does not look like a SIRAH installation "
            f"(expected to find leaprc.sirah there)."
        )
    return sirah_dir


def check_bundled_params():
    """Sanity check the bundled files are all present (protects against a
    partial checkout/clone) before doing any real work."""
    missing = [p for p in [DNA_VF_LIB, REPEAT_LIB, CATIONS_G4_LIB, RUN_SCRIPT, *frcmod_paths()]
               if not os.path.isfile(p)]
    missing += [etatheta_grid_path(k) for k in CMAP_ET_GRIDS if not os.path.isfile(etatheta_grid_path(k))]
    missing += [chi_grid_path(b) for b in CMAP_BASES if not os.path.isfile(chi_grid_path(b))]
    if missing:
        raise SystemExit(
            "Missing bundled parameter file(s):\n  " + "\n  ".join(missing) +
            "\nThis looks like a partial checkout of the repo."
        )

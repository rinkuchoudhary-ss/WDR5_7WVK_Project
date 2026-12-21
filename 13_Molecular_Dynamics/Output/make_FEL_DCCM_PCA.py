#!/usr/bin/env python3
r"""
make_FEL_DCCM_PCA.py
====================
FEL, DCCM and PCA figures in the AntiFungal-Project3 house style, built
directly from the GROMACS output in each results_* folder.

Derived from the three single-purpose scripts in this folder
(FELGraph1.py, DCCM.py, 3D_PCA.py): same colour maps, same Times New Roman
typography, but non-interactive, looping over every system/replicate and
tiling the panels with letters.

Input   <ROOT>\results_<system>_<R1|R2>\
            md_<name>_gibbs.txt        3 columns: PC1  PC2  dG
            md_<name>_dccm.dat         gmx covar -ascii, 3 values per line
            2dproj_md_<name>_1_2.xvg   PC1 vs PC2
            3dproj_md_<name>_1_3.xvg   PC1 vs PC3

Output  <ROOT>\MD_plots_R1_R2\
            FEL_combined.png     4 systems x R1|R2, 3D free-energy surfaces
            DCCM_combined.png    4 systems x R1|R2, correlation heat maps
            PCA_combined.png     one 3D scatter per system, R1 + R2 overlaid
            dccm_matrices\<SYS>_<REP>.csv

Usage
-----
    py -3 make_FEL_DCCM_PCA.py
    py -3 make_FEL_DCCM_PCA.py --only dccm --dpi 300
    py -3 make_FEL_DCCM_PCA.py --pca-stride 10
"""
from __future__ import annotations

import argparse
import os
import re
import string
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import cm
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401  (registers 3d projection)
from scipy.interpolate import griddata

# ======================================================================
# CONFIG
# ======================================================================
ROOT = Path(__file__).resolve().parent
OUTDIR_NAME = "MD_plots_R1_R2"

# NOTE: the S1285 R1 run is in `results_1285_R1` (no leading S), so both
# spellings are mapped to WDS3.
RENAME = {
    "6IQ":   "6IQ",
    "S115":  "WDS1",
    "S1215": "WDS2",
    "S1285": "WDS3",
    "1285":  "WDS3",
    "S1425": "WDS4",
    "S1594": "WDS5",
}
SYSTEMS = ["6IQ", "WDS1", "WDS2", "WDS3", "WDS4", "WDS5"]
REPLICATES = ["R1", "R2"]

COLOUR_R1 = "#1E90FF"      # blue
COLOUR_R2 = "#F01E78"      # pink

DPI = 600
OUT_FMT = "png"
PCA_STRIDE = 5             # plot every Nth frame in the 3D scatter

FONT_FAMILY = "Times New Roman"
FONT_SIZE = 15
FONT_FALLBACKS = ["Times New Roman", "Times", "Liberation Serif",
                  "Nimbus Roman", "Nimbus Roman No9 L", "FreeSerif",
                  "STIXGeneral", "DejaVu Serif"]
PANEL_LETTER_SIZE = 20

FEL_CMAP = cm.jet          # as in FELGraph1.py
DCCM_CMAP = cm.inferno     # as in DCCM.py
# ======================================================================


def setup_font() -> None:
    from matplotlib import font_manager as fm
    available = {f.name for f in fm.fontManager.ttflist}
    wanted = [FONT_FAMILY] + [f for f in FONT_FALLBACKS if f != FONT_FAMILY]
    chosen = next((f for f in wanted if f in available), None)
    matplotlib.rcParams["font.family"] = "serif"
    matplotlib.rcParams["font.serif"] = wanted
    matplotlib.rcParams["font.size"] = FONT_SIZE
    matplotlib.rcParams["mathtext.fontset"] = "stix"
    matplotlib.rcParams["pdf.fonttype"] = 42
    matplotlib.rcParams["ps.fonttype"] = 42
    print(f"font   : {chosen}, {FONT_SIZE} pt"
          if chosen == FONT_FAMILY else
          f"NOTE: '{FONT_FAMILY}' unavailable; using '{chosen}'")


def discover(root: Path) -> dict:
    found = {}
    for d in sorted(root.iterdir()):
        if not d.is_dir() or not d.name.startswith("results_"):
            continue
        m = re.match(r"results_(.+)_(R\d+)$", d.name)
        if m:
            found[(RENAME.get(m.group(1), m.group(1)), m.group(2))] = d
    return found


def one(folder: Path, pattern: str):
    hits = [f for f in sorted(os.listdir(folder)) if re.match(pattern, f)]
    return folder / hits[0] if hits else None


def read_xvg(path: Path) -> np.ndarray:
    rows = []
    with open(path, errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s or s[0] in "#@&":
                continue
            try:
                rows.append([float(v) for v in s.split()])
            except ValueError:
                continue
    return np.asarray(rows)


def grid_axes(n_panels, ncols, figsize_per, projection=None):
    nrows = -(-n_panels // ncols)
    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(figsize_per[0] * ncols, figsize_per[1] * nrows),
        squeeze=False,
        subplot_kw=({"projection": projection} if projection else None))
    return fig, axes, nrows


def letter(ax, idx, three_d=False):
    txt = string.ascii_uppercase[idx]
    if three_d:
        ax.text2D(0.02, 0.95, txt, transform=ax.transAxes,
                  fontsize=PANEL_LETTER_SIZE, va="top", ha="left")
    else:
        ax.text(0.02, 0.97, txt, transform=ax.transAxes,
                fontsize=PANEL_LETTER_SIZE, va="top", ha="left")


# ----------------------------------------------------------------------
# FEL
# ----------------------------------------------------------------------
def build_fel(folders, outdir):
    runs = [(s, r) for s in SYSTEMS for r in REPLICATES
            if (s, r) in folders]
    fig, axes, nrows = grid_axes(len(runs), len(REPLICATES), (6.0, 5.0),
                                 projection="3d")
    n = 0
    for i, (sysname, rep) in enumerate(runs):
        ax = axes[i // len(REPLICATES)][i % len(REPLICATES)]
        f = one(folders[(sysname, rep)], r"^.*_gibbs\.txt$")
        if f is None:
            ax.set_axis_off()
            print(f"  [FEL] {sysname} {rep}: no gibbs file")
            continue
        x, y, z = np.loadtxt(f).T
        X, Y = np.unique(x), np.unique(y)
        X1, Y1 = np.meshgrid(X, Y)
        Z = griddata((x, y), z, (X1, Y1), method="cubic")

        ax.plot_surface(X1, Y1, Z, rstride=1, cstride=1, alpha=1,
                        cmap=FEL_CMAP, linewidth=0.0, antialiased=True)
        cset = ax.contourf(X1, Y1, Z, zdir="z", offset=0, cmap=FEL_CMAP,
                           antialiased=True, vmin=0, vmax=18)
        ax.set_xlabel("PC1", fontsize=FONT_SIZE, labelpad=4)
        ax.set_ylabel("PC2", fontsize=FONT_SIZE, labelpad=8)
        ax.set_zlabel("Free energy (kJ/mol)", fontsize=FONT_SIZE, labelpad=10)
        ax.text2D(0.5, -0.12, f"{sysname}_{rep}", ha="center", va="bottom",
                  fontsize=FONT_SIZE + 3, transform=ax.transAxes)
        cbar = fig.colorbar(cset, ax=ax, shrink=0.6, aspect=20,
                            ticks=range(0, 21, 2), location="left")
        cbar.ax.yaxis.set_ticks_position("right")
        letter(ax, i, three_d=True)
        n += 1

    for j in range(len(runs), nrows * len(REPLICATES)):
        axes[j // len(REPLICATES)][j % len(REPLICATES)].set_axis_off()

    out = outdir / f"FEL_combined.{OUT_FMT}"
    fig.savefig(out, dpi=DPI, bbox_inches="tight", facecolor="white",
                pad_inches=0.15)
    plt.close(fig)
    print(f"  -> {out.name}   ({n} panels)")


# ----------------------------------------------------------------------
# DCCM
# ----------------------------------------------------------------------
def dccm_matrix(path: Path) -> np.ndarray:
    """gmx covar -ascii -> residue-residue cross-correlation matrix.

    The file holds the 3N x 3N covariance matrix, three values per line.
    Each residue pair is the trace of its 3x3 block; the correlation is
    then C_ij / sqrt(C_ii * C_jj). Vectorised equivalent of DCCM.py.
    """
    vals = np.loadtxt(path).ravel()
    n3 = int(round(np.sqrt(vals.size)))
    if n3 * n3 != vals.size or n3 % 3:
        raise ValueError(f"{path.name}: {vals.size} values is not a 3N x 3N matrix")
    nres = n3 // 3
    cov = np.trace(vals.reshape(nres, 3, nres, 3), axis1=1, axis2=3)
    d = np.sqrt(np.diag(cov))
    return cov / np.outer(d, d)


def build_dccm(folders, outdir):
    csvdir = outdir / "dccm_matrices"
    csvdir.mkdir(parents=True, exist_ok=True)
    runs = [(s, r) for s in SYSTEMS for r in REPLICATES if (s, r) in folders]
    fig, axes, nrows = grid_axes(len(runs), len(REPLICATES), (6.0, 5.2))
    n = 0
    for i, (sysname, rep) in enumerate(runs):
        ax = axes[i // len(REPLICATES)][i % len(REPLICATES)]
        f = one(folders[(sysname, rep)], r"^.*_dccm\.dat$")
        if f is None:
            ax.set_axis_off()
            print(f"  [DCCM] {sysname} {rep}: no dccm file")
            continue
        corr = dccm_matrix(f)
        np.savetxt(csvdir / f"{sysname}_{rep}.csv", corr, delimiter=",",
                   fmt="%.6f")
        im = ax.imshow(corr, cmap=DCCM_CMAP, vmin=-1, vmax=1, origin="lower")
        cbar = fig.colorbar(im, ax=ax, shrink=0.85)
        cbar.ax.tick_params(labelsize=FONT_SIZE - 3)
        ax.set_xlabel("Residue index", fontsize=FONT_SIZE)
        ax.set_ylabel("Residue index", fontsize=FONT_SIZE)
        ax.set_title(f"{sysname}_{rep}", fontsize=FONT_SIZE + 2)
        ax.tick_params(labelsize=FONT_SIZE - 3)
        letter(ax, i)
        n += 1
        print(f"     {sysname}_{rep}: {corr.shape[0]} residues")

    for j in range(len(runs), nrows * len(REPLICATES)):
        axes[j // len(REPLICATES)][j % len(REPLICATES)].set_axis_off()

    fig.tight_layout()
    out = outdir / f"DCCM_combined.{OUT_FMT}"
    fig.savefig(out, dpi=DPI, bbox_inches="tight", facecolor="white",
                pad_inches=0.15)
    plt.close(fig)
    print(f"  -> {out.name}   ({n} panels, matrices in dccm_matrices\\)")


# ----------------------------------------------------------------------
# PCA
# ----------------------------------------------------------------------
def build_pca(folders, outdir, stride):
    present = [s for s in SYSTEMS
               if any((s, r) in folders for r in REPLICATES)]
    fig, axes, nrows = grid_axes(len(present), 2, (6.5, 5.5),
                                 projection="3d")
    n = 0
    for i, sysname in enumerate(present):
        ax = axes[i // 2][i % 2]
        plotted = False
        for rep, col in (("R1", COLOUR_R1), ("R2", COLOUR_R2)):
            folder = folders.get((sysname, rep))
            if folder is None:
                continue
            f2 = one(folder, r"^2dproj_.*\.xvg$")
            f3 = one(folder, r"^3dproj_.*\.xvg$")
            if f2 is None or f3 is None:
                print(f"  [PCA] {sysname} {rep}: projection file missing")
                continue
            d2, d3 = read_xvg(f2), read_xvg(f3)
            m = min(len(d2), len(d3))
            ax.scatter(d2[:m:stride, 0], d2[:m:stride, 1], d3[:m:stride, 1],
                       color=col, label=f"{sysname}_{rep}", s=3.0, alpha=0.6,
                       depthshade=False)
            plotted = True
        if not plotted:
            ax.set_axis_off()
            continue
        ax.set_xlabel("PC1 (nm)", labelpad=4)
        ax.set_ylabel("PC2 (nm)", labelpad=6)
        ax.set_zlabel("PC3 (nm)", labelpad=6)
        ax.set_title(sysname, fontsize=FONT_SIZE + 3, pad=0)
        ax.legend(loc="upper right", frameon=False,
                  fontsize=FONT_SIZE - 3, markerscale=3)
        ax.set_box_aspect(None, zoom=0.85)
        ax.grid(True)
        letter(ax, i, three_d=True)
        n += 1

    for j in range(len(present), nrows * 2):
        axes[j // 2][j % 2].set_axis_off()

    out = outdir / f"PCA_combined.{OUT_FMT}"
    fig.savefig(out, dpi=DPI, bbox_inches="tight", facecolor="white",
                pad_inches=0.15)
    plt.close(fig)
    print(f"  -> {out.name}   ({n} panels, every {stride}th frame)")


# ----------------------------------------------------------------------
def main() -> int:
    global DPI, OUT_FMT

    ap = argparse.ArgumentParser(description="FEL / DCCM / PCA figures")
    ap.add_argument("--root", default=str(ROOT))
    ap.add_argument("--out", default=None)
    ap.add_argument("--dpi", type=int, default=DPI)
    ap.add_argument("--format", dest="fmt", default=OUT_FMT)
    ap.add_argument("--pca-stride", type=int, default=PCA_STRIDE)
    ap.add_argument("--only", choices=["fel", "dccm", "pca"], default=None,
                    help="build just one figure")
    a = ap.parse_args()

    root = Path(a.root)
    DPI, OUT_FMT = a.dpi, a.fmt
    outdir = Path(a.out) if a.out else root / OUTDIR_NAME
    outdir.mkdir(parents=True, exist_ok=True)

    setup_font()
    folders = discover(root)
    if not folders:
        print(f"ERROR: no results_* folders under {root}")
        return 1
    print(f"root   : {root}\noutput : {outdir}\n"
          f"runs   : {len(folders)}   ({OUT_FMT}, {DPI} dpi)\n")

    jobs = [a.only] if a.only else ["fel", "dccm", "pca"]
    for job in jobs:
        print(f"[{job.upper()}]")
        try:
            if job == "fel":
                build_fel(folders, outdir)
            elif job == "dccm":
                build_dccm(folders, outdir)
            else:
                build_pca(folders, outdir, a.pca_stride)
        except Exception as exc:                                # noqa: BLE001
            print(f"  FAILED: {type(exc).__name__}: {exc}")

    print("\nDone.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

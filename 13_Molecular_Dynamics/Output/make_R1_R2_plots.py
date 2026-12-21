#!/usr/bin/env python3
r"""
make_R1_R2_plots.py
===================
MD analysis figures in the AntiFungal-Project3 house style.

Layout (matches <...>\AntiFungal-Project3\MD_plots_R1_R2\ligand_combined.png)
----------------------------------------------------------------------------
One panel per system, tiled into a grid, panels lettered A, B, C ...
Each panel carries three raw traces:

    <SYS>_R1   blue
    <SYS>_R2   pink
    Average    black   (mean of the two replicates, frame by frame)

Every panel keeps its own y-scale. Times New Roman, no grid, ticks outward,
legend inside the panel in two columns.

Input   <ROOT>\results_<system>_<R1|R2>\*.xvg
Output  <ROOT>\MD_plots_R1_R2\ligand_combined.png, backbone_combined.png, ...

Usage
-----
    python make_R1_R2_plots.py
    python make_R1_R2_plots.py --dpi 300            # quick draft
    python make_R1_R2_plots.py --format tiff        # journal submission
    python make_R1_R2_plots.py --ncols 2            # panels per row
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import string
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# ======================================================================
# CONFIG
# ======================================================================
ROOT = Path(__file__).resolve().parent
OUTDIR_NAME = "MD_plots_R1_R2"

# folder token -> display name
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
# panel order, A B C D ...
SYSTEMS = ["6IQ", "WDS1", "WDS2", "WDS3", "WDS4", "WDS5"]
REPLICATES = ["R1", "R2"]

COLOUR_R1 = "#1E90FF"      # blue
COLOUR_R2 = "#F01E78"      # pink
COLOUR_AV = "#000000"      # black

NCOLS = 2                  # panels per row
PANEL_W = 7.2              # inches
PANEL_H = 4.0
LINEWIDTH = 0.7
DPI = 600
OUT_FMT = "png"

FONT_FAMILY = "Times New Roman"
FONT_SIZE = 16
FONT_FALLBACKS = ["Times New Roman", "Times", "Liberation Serif",
                  "Nimbus Roman", "Nimbus Roman No9 L", "FreeSerif",
                  "STIXGeneral", "DejaVu Serif"]
PANEL_LETTER_SIZE = 20
LEGEND_HEADROOM = 0.30     # fraction of the y-range kept clear above the data

# key -> (output stem, filename regex, ylabel, xlabel, x scale)
METRICS = [
    ("ligand",   "ligand_combined",   r"^rmsd_ligand_.*\.xvg$",
     "Ligand RMSD (nm)", "Time (ns)", 1.0),
    ("backbone", "backbone_combined", r"^backbone_prot_rmsd_.*\.xvg$",
     "Backbone RMSD (nm)", "Time (ns)", 1.0),
    ("rmsf",     "RMSF_combined",     r"^rmsf_.*\.xvg$",
     "RMSF (nm)", "Residue number", 1.0),
    ("rog",      "ROG_combined",      r"^RoG_.*\.xvg$",
     "Radius of gyration (nm)", "Time (ns)", 0.001),
    ("sasa",     "SASA_combined",     r"^.*_SASA\.xvg$",
     "SASA (nm\u00b2)", "Time (ns)", 1.0),
    ("hbond",    "hbond_combined",    r"^hbonds_.*\.xvg$",
     "No. of H-bonds", "Time (ns)", 0.001),
]
# ======================================================================


def setup_font() -> None:
    from matplotlib import font_manager as fm
    available = {f.name for f in fm.fontManager.ttflist}
    wanted = [FONT_FAMILY] + [f for f in FONT_FALLBACKS if f != FONT_FAMILY]
    chosen = next((f for f in wanted if f in available), None)
    matplotlib.rcParams["font.family"] = "serif"
    matplotlib.rcParams["font.serif"] = wanted
    matplotlib.rcParams["font.size"] = FONT_SIZE
    matplotlib.rcParams["axes.labelsize"] = FONT_SIZE
    matplotlib.rcParams["xtick.labelsize"] = FONT_SIZE - 2
    matplotlib.rcParams["ytick.labelsize"] = FONT_SIZE - 2
    matplotlib.rcParams["mathtext.fontset"] = "stix"
    matplotlib.rcParams["pdf.fonttype"] = 42
    matplotlib.rcParams["ps.fonttype"] = 42
    if chosen != FONT_FAMILY:
        print(f"NOTE: '{FONT_FAMILY}' not visible to matplotlib; using "
              f"'{chosen}'. Clear the cache if it is installed:\n"
              "      python -c \"import matplotlib as m,shutil;"
              "shutil.rmtree(m.get_cachedir(),ignore_errors=True)\"")
    else:
        print(f"font   : {chosen}, {FONT_SIZE} pt")


def read_xvg(path: Path):
    xs, ys = [], []
    with open(path, errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s or s[0] in "#@&":
                continue
            p = s.split()
            try:
                xs.append(float(p[0]))
                ys.append(float(p[1]))
            except (ValueError, IndexError):
                continue
    return np.asarray(xs), np.asarray(ys)


def discover(root: Path) -> dict:
    found = {}
    for d in sorted(root.iterdir()):
        if not d.is_dir() or not d.name.startswith("results_"):
            continue
        m = re.match(r"results_(.+)_(R\d+)$", d.name)
        if not m:
            continue
        token, rep = m.group(1), m.group(2)
        found[(RENAME.get(token, token), rep)] = d
    return found


def series_for(folder: Path, pattern: str, xscale: float):
    hits = [f for f in sorted(os.listdir(folder)) if re.match(pattern, f)]
    if not hits:
        return None
    x, y = read_xvg(folder / hits[0])
    if len(x) == 0:
        return None
    return x * xscale, y


def average(sa, sb):
    """Frame-by-frame mean of two runs, on the shorter common x grid."""
    if sa is None:
        return sb
    if sb is None:
        return sa
    xa, ya = sa
    xb, yb = sb
    if len(xa) == len(xb) and np.allclose(xa, xb):
        return xa, (ya + yb) / 2.0
    lo, hi = max(xa.min(), xb.min()), min(xa.max(), xb.max())
    n = min(len(xa), len(xb))
    xg = np.linspace(lo, hi, n)
    return xg, (np.interp(xg, xa, ya) + np.interp(xg, xb, yb)) / 2.0


def main() -> int:
    global DPI, OUT_FMT, FONT_SIZE, NCOLS

    ap = argparse.ArgumentParser(description="R1/R2/Average MD figures")
    ap.add_argument("--root", default=str(ROOT))
    ap.add_argument("--out", default=None)
    ap.add_argument("--dpi", type=int, default=DPI)
    ap.add_argument("--format", dest="fmt", default=OUT_FMT)
    ap.add_argument("--ncols", type=int, default=NCOLS)
    ap.add_argument("--font-size", type=float, default=FONT_SIZE)
    a = ap.parse_args()

    root = Path(a.root)
    DPI, OUT_FMT, NCOLS, FONT_SIZE = a.dpi, a.fmt, a.ncols, a.font_size
    outdir = Path(a.out) if a.out else root / OUTDIR_NAME
    outdir.mkdir(parents=True, exist_ok=True)

    setup_font()
    folders = discover(root)
    if not folders:
        print(f"ERROR: no results_* folders under {root}")
        return 1

    present = [s for s in SYSTEMS if any((s, r) in folders for r in REPLICATES)]
    print(f"root   : {root}\noutput : {outdir}\n"
          f"systems: {', '.join(present)}  ({OUT_FMT}, {DPI} dpi)\n")

    letters = list(string.ascii_uppercase)
    summary, missing = [], []

    for key, stem, pattern, ylabel, xlabel, xscale in METRICS:
        nrows = -(-len(present) // NCOLS)
        fig, axes = plt.subplots(nrows, NCOLS,
                                 figsize=(PANEL_W * NCOLS, PANEL_H * nrows),
                                 squeeze=False)
        drawn = 0

        for i, sysname in enumerate(present):
            ax = axes[i // NCOLS][i % NCOLS]
            runs = {}
            for rep in REPLICATES:
                folder = folders.get((sysname, rep))
                if folder is None:
                    missing.append(f"{sysname} {rep} (folder)")
                    continue
                s = series_for(folder, pattern, xscale)
                if s is None:
                    missing.append(f"{sysname} {rep} ({key})")
                    continue
                runs[rep] = s

            if not runs:
                ax.text(0.5, 0.5, "not found", ha="center", va="center",
                        color="0.6", transform=ax.transAxes)
                ax.set_xticks([]); ax.set_yticks([])
                continue

            for rep, col in (("R1", COLOUR_R1), ("R2", COLOUR_R2)):
                if rep in runs:
                    x, y = runs[rep]
                    ax.plot(x, y, color=col, lw=LINEWIDTH,
                            label=f"{sysname}_{rep}")
                    drawn += 1
                    n_eq = max(1, int(len(y) * 0.20))
                    summary.append(dict(
                        metric=key, system=sysname, replicate=rep,
                        frames=len(y), x_max=round(float(x.max()), 2),
                        mean_all=round(float(np.mean(y)), 4),
                        mean_last20=round(float(np.mean(y[-n_eq:])), 4),
                        sd_last20=round(float(np.std(y[-n_eq:])), 4),
                        max=round(float(np.max(y)), 4)))

            if len(runs) == 2:
                xa, ya = average(runs["R1"], runs["R2"])
                ax.plot(xa, ya, color=COLOUR_AV, lw=LINEWIDTH, label="Average")
                n_eq = max(1, int(len(ya) * 0.20))
                summary.append(dict(
                    metric=key, system=sysname, replicate="Average",
                    frames=len(ya), x_max=round(float(xa.max()), 2),
                    mean_all=round(float(np.mean(ya)), 4),
                    mean_last20=round(float(np.mean(ya[-n_eq:])), 4),
                    sd_last20=round(float(np.std(ya[-n_eq:])), 4),
                    max=round(float(np.max(ya)), 4)))

            ax.set_xlabel(xlabel)
            ax.set_ylabel(ylabel)
            ax.margins(x=0)

            # headroom so the two-column legend never sits on the traces
            allv = np.concatenate([y for _, y in runs.values()])
            ymax, ymin = float(allv.max()), float(allv.min())
            lo = 0.0 if key not in ("rmsf", "rog", "sasa") else ymin - 0.05 * (ymax - ymin)
            ax.set_ylim(lo, ymax + LEGEND_HEADROOM * (ymax - lo))
            ax.tick_params(direction="out", length=5, width=1.0)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            ax.legend(frameon=False, ncol=2, loc="upper center",
                      fontsize=FONT_SIZE - 3, handlelength=1.6,
                      columnspacing=1.2, borderaxespad=0.2)
            ax.text(0.02, 0.97, letters[i], transform=ax.transAxes,
                    fontsize=PANEL_LETTER_SIZE, va="top", ha="left")

        for j in range(len(present), nrows * NCOLS):      # hide spare slots
            axes[j // NCOLS][j % NCOLS].set_visible(False)

        if drawn == 0:
            plt.close(fig)
            print(f"  [{key}] nothing found, skipped")
            continue

        fig.tight_layout()
        out = outdir / f"{stem}.{OUT_FMT}"
        fig.savefig(out, dpi=DPI, bbox_inches="tight", facecolor="white",
                    pad_inches=0.15)
        plt.close(fig)
        print(f"  -> {out.name}   ({len(present)} panels)")

    if summary:
        csv_path = outdir / "summary_statistics.csv"
        with open(csv_path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()))
            w.writeheader()
            w.writerows(summary)
        print(f"\n  -> summary_statistics.csv   ({len(summary)} rows)")

    print("\nDone.")
    if missing:
        print(f"{len(missing)} item(s) not found:")
        for m in missing:
            print("   ", m)
    return 0


if __name__ == "__main__":
    sys.exit(main())

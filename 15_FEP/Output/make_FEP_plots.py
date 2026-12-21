#!/usr/bin/env python3
r"""
make_FEP_plots.py
=================
FEP plots for Project 5 (WDR5 / 7WVK), in the style of
<...>\Rinku_Chk1\FEP\scatter_plot_new.py and cummulative_new.py.

Reads   <ROOT>\collected_mdps_<name>\final_energies.txt   (gmx bar output)
Writes  <ROOT>\FEP_plots\
            FEP_All_Compounds_Lambda.png     per-window dG against lambda
            FEP_Cumulative_All_Compounds.png running sum of dG
            FEP_scatter.xlsx                 same layout as the reference
                                             sheet, so the original two
                                             scripts can be run on it
            FEP_totals.csv                   total dG and propagated error

Compound naming matches the MD figures: 6IQ, WDS1, WDS2, WDS3, WDS4, WDS5.

Units: final_energies.txt is in kJ/mol; values are converted to kcal/mol
(--units kJ keeps the original).

Usage
-----
    py -3 make_FEP_plots.py
    py -3 make_FEP_plots.py --units kJ
    py -3 make_FEP_plots.py --errorbars
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# ======================================================================
ROOT = Path(__file__).resolve().parent
OUTDIR_NAME = "FEP_plots"

RENAME = {
    "6IQ":   "6IQ",
    "S115":  "WDS1",
    "S1215": "WDS2",
    "S1285": "WDS3",
    "S1425": "WDS4",
    "S1594": "WDS5",
}
COMPOUNDS = ["6IQ", "WDS1", "WDS2", "WDS3", "WDS4", "WDS5"]
MARKERS = ["o", "s", "^", "D", "v", "P"]

KJ_PER_KCAL = 4.184
DPI = 300
FIGSIZE = (16, 7)

FONT_FAMILY = "Times New Roman"
FONT_FALLBACKS = ["Times New Roman", "Times", "Liberation Serif",
                  "Nimbus Roman", "Nimbus Roman No9 L", "FreeSerif",
                  "STIXGeneral", "DejaVu Serif"]

POINT_RE = re.compile(
    r"^point\s+(\d+)\s*-\s*(\d+),\s*DG\s+(-?[\d.]+)\s*\+/-\s*([\d.]+)")
TOTAL_RE = re.compile(
    r"^total\s+(\d+)\s*-\s*(\d+),\s*DG\s+(-?[\d.]+)\s*\+/-\s*([\d.]+)")
# ======================================================================


def setup_font(size: float) -> None:
    from matplotlib import font_manager as fm
    available = {f.name for f in fm.fontManager.ttflist}
    wanted = [FONT_FAMILY] + [f for f in FONT_FALLBACKS if f != FONT_FAMILY]
    chosen = next((f for f in wanted if f in available), None)
    plt.rcParams["font.family"] = "serif"
    plt.rcParams["font.serif"] = wanted
    plt.rcParams["font.size"] = size
    plt.rcParams["axes.labelsize"] = size + 4
    plt.rcParams["xtick.labelsize"] = size
    plt.rcParams["ytick.labelsize"] = size
    plt.rcParams["legend.fontsize"] = size - 2
    plt.rcParams["mathtext.fontset"] = "stix"
    print(f"font   : {chosen}"
          if chosen == FONT_FAMILY else
          f"NOTE: '{FONT_FAMILY}' unavailable; using '{chosen}'")


def parse(path: Path):
    """-> (labels, dG array, error array, total, total_error) in kJ/mol."""
    labels, dg, err = [], [], []
    total = total_err = None
    for line in open(path, errors="replace"):
        s = line.strip()
        m = POINT_RE.match(s)
        if m:
            labels.append(f"{m.group(1)} \u2013 {m.group(2)}")
            dg.append(float(m.group(3)))
            err.append(float(m.group(4)))
            continue
        m = TOTAL_RE.match(s)
        if m:
            total, total_err = float(m.group(3)), float(m.group(4))
    return labels, np.array(dg), np.array(err), total, total_err


def main() -> int:
    ap = argparse.ArgumentParser(description="FEP lambda and cumulative plots")
    ap.add_argument("--root", default=str(ROOT))
    ap.add_argument("--out", default=None)
    ap.add_argument("--dpi", type=int, default=DPI)
    ap.add_argument("--units", choices=["kcal", "kJ"], default="kcal")
    ap.add_argument("--errorbars", action="store_true",
                    help="show the gmx bar uncertainty on each window")
    ap.add_argument("--font-size", type=float, default=20)
    a = ap.parse_args()

    root = Path(a.root)
    outdir = Path(a.out) if a.out else root / OUTDIR_NAME
    outdir.mkdir(parents=True, exist_ok=True)
    scale = 1.0 / KJ_PER_KCAL if a.units == "kcal" else 1.0
    unit = "kcal/mol" if a.units == "kcal" else "kJ/mol"

    setup_font(a.font_size)

    data, labels = {}, None
    for d in sorted(root.iterdir()):
        if not d.is_dir() or not d.name.startswith("collected_mdps"):
            continue
        token = re.sub(r"^collected_mdps_?", "", d.name)
        name = RENAME.get(token, token)
        f = d / "final_energies.txt"
        if not f.is_file():
            print(f"  {name}: no final_energies.txt")
            continue
        lab, dg, err, tot, toterr = parse(f)
        if not len(dg):
            print(f"  {name}: no 'point' lines parsed")
            continue
        if labels is None:
            labels = lab
        elif lab != labels:
            print(f"  WARNING: {name} has different lambda windows "
                  f"({len(lab)} vs {len(labels)})")
        data[name] = dict(labels=lab, dg=dg * scale, err=err * scale,
                          total=tot * scale if tot is not None else None,
                          total_err=toterr * scale if toterr else None,
                          sum_windows=float(dg.sum()) * scale)
        print(f"  {name:<6s} {len(dg)} windows   total "
              f"{data[name]['total']:+8.2f} +/- {data[name]['total_err']:.2f} {unit}")

    if not data:
        print(f"ERROR: no collected_mdps_* folders with data under {root}")
        return 1

    order = [c for c in COMPOUNDS if c in data] + \
            [c for c in data if c not in COMPOUNDS]

    # Master lambda axis: the union of every window seen, in numeric order.
    # A run that stopped early leaves a gap at the missing windows instead of
    # shifting its curve left against the others.
    seen = []
    for c in order:
        for lab in data[c]["labels"]:
            if lab not in seen:
                seen.append(lab)
    labels = sorted(seen,
                    key=lambda s: [int(v) for v in s.split(" \u2013 ")])
    index = {lab: i for i, lab in enumerate(labels)}
    for c in order:
        arr = np.full(len(labels), np.nan)
        earr = np.full(len(labels), np.nan)
        for lab, v, e in zip(data[c]["labels"], data[c]["dg"], data[c]["err"]):
            arr[index[lab]] = v
            earr[index[lab]] = e
        cum = np.cumsum(np.nan_to_num(arr))
        cum[np.isnan(arr)] = np.nan
        data[c].update(dg_aligned=arr, err_aligned=earr, cum_aligned=cum)
        missing = [lab for lab in labels if lab not in data[c]["labels"]]
        if missing:
            print(f"  NOTE: {c} is missing window(s) {', '.join(missing)}"
                  f" - plotted as a gap, total is over "
                  f"{len(data[c]['dg'])} windows only")
    x = np.arange(len(labels))

    # ---------------- per-window dG ------------------------------------
    plt.figure(figsize=FIGSIZE)
    for comp, mark in zip(order, MARKERS * 4):
        d = data[comp]
        if a.errorbars:
            plt.errorbar(x, d["dg_aligned"], yerr=d["err_aligned"],
                         marker=mark, lw=2.5,
                         capsize=3, label=comp)
        else:
            plt.plot(x, d["dg_aligned"], marker=mark, lw=2.5, label=comp)
            plt.scatter(x, d["dg_aligned"], s=70)
    plt.axhline(0, lw=1.5, color="0.3")
    plt.xlabel("Lambda windows")
    plt.ylabel(f"$\\Delta$G ({unit})")
    plt.xticks(x, labels, rotation=45)
    plt.legend(ncol=2)
    plt.tight_layout()
    p1 = outdir / "FEP_All_Compounds_Lambda.png"
    plt.savefig(p1, dpi=a.dpi)
    plt.close()
    print(f"\n  -> {p1.name}")

    # ---------------- cumulative dG ------------------------------------
    plt.figure(figsize=FIGSIZE)
    for comp, mark in zip(order, MARKERS * 4):
        cum = data[comp]["cum_aligned"]
        plt.plot(x, cum, marker=mark, lw=2.5, label=comp)
        plt.scatter(x, cum, s=80)
    plt.axhline(0, lw=1.5, color="0.3")
    plt.xlabel("Lambda windows")
    plt.ylabel(f"Cumulative $\\Delta$G ({unit})")
    plt.xticks(x, labels, rotation=45)
    plt.legend(ncol=2)
    plt.tight_layout()
    p2 = outdir / "FEP_Cumulative_All_Compounds.png"
    plt.savefig(p2, dpi=a.dpi)
    plt.close()
    print(f"  -> {p2.name}")

    # ---------------- spreadsheet in the reference layout --------------
    rows = []
    for i, lab in enumerate(labels):
        rows.append([lab] + ["" if np.isnan(data[c]["dg_aligned"][i])
                             else round(float(data[c]["dg_aligned"][i]), 4)
                             for c in order])
    rows.append(["Total"] + [round(float(data[c]["total"]), 4) for c in order])
    header = ["Points (lamda windows)"] + order

    try:
        import pandas as pd
        pd.DataFrame(rows, columns=header).to_excel(
            outdir / "FEP_scatter.xlsx", index=False)
        print(f"  -> FEP_scatter.xlsx")
    except Exception as exc:                                   # noqa: BLE001
        print(f"  (xlsx not written: {exc})")

    with open(outdir / "FEP_scatter.csv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
    print(f"  -> FEP_scatter.csv")

    with open(outdir / "FEP_totals.csv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["compound", f"total_dG_{a.units}",
                    f"error_{a.units}", f"sum_of_windows_{a.units}",
                    "n_windows"])
        for c in order:
            d = data[c]
            w.writerow([c, round(d["total"], 4), round(d["total_err"], 4),
                        round(d["sum_windows"], 4), len(d["dg"])])
    print(f"  -> FEP_totals.csv")

    print("\nDone.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

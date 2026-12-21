#!/usr/bin/env python3
r"""
make_2D_structures.py
=====================
2D depictions of the 17 WDR5 (7WVK) candidates that passed the three-stage
docking funnel, together with the co-crystal reference ligand 6IQ.

Each panel is labelled with every score the compound has accumulated:
    SilicoDock top1 (higher = better)
    ant / PLANTS CHEMPLP (lower = better)
    LigandLock AutoDock affinity, kcal/mol (lower = better)
    SilicoScreen probability and applicability-domain flag

Output  top17_7WVK_2D_structures.png / .pdf  (same folder)

Usage
-----
    py -3 make_2D_structures.py
"""
from __future__ import annotations

import csv
import os
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem import rdCoordGen
from rdkit.Chem.Draw import rdMolDraw2D

RDLogger.DisableLog("rdApp.*")

HERE = os.path.dirname(os.path.abspath(__file__))
RANK = os.path.join(HERE, "finalized_ranking_report.csv")
SCOR = os.path.join(HERE, "input", "17_silicodock_input_scores.csv")

# ligand 6IQ from PDB 7WVK, the self-docking reference
COCRYSTAL_SMILES = "Clc1c(S(=O)(=O)n2c3c(cccc3)nc2)cc(Cl)cc1"
COCRYSTAL_KEYS = ("out_cocr", "cocr", "7WVK")

NCOLS = 3
CELL = (560, 470)


def load() -> list:
    prev = {}
    with open(SCOR, newline="") as fh:
        for r in csv.DictReader(fh):
            prev[r["Ligand"].strip()] = r

    panels = []
    with open(RANK, newline="") as fh:
        for r in csv.DictReader(fh):
            name = r["complex"].strip()
            if (r.get("status") or "").strip().lower() != "ok":
                print("  skipping %s (status=%s)" % (name, r.get("status")))
                continue
            try:
                sd = float(r["top1_score"])
            except (TypeError, ValueError):
                print("  skipping %s (unparsable top1_score)" % name)
                continue

            if name in COCRYSTAL_KEYS:
                panels.append({
                    "label": "6IQ  (co-crystal reference)",
                    "smiles": COCRYSTAL_SMILES,
                    "sd": sd,
                    # LigandLock -6.3 = pose 5, ligand RMSD < 2 A; the screening threshold
                    "note": "SilicoDock %.3f   |   CHEMPLP -82.56   |   LigandLock -6.3 kcal/mol\n"
                            "SilicoDock pose %s   |   screening threshold"
                            % (sd, r["top1_pose"].replace(".sdf", "")),
                })
                continue

            p = prev.get(name)
            if p is None:
                print("  WARNING: %s absent from %s" % (name, os.path.basename(SCOR)))
                continue
            ad = "in-AD" if str(p["AD_Overall"]).strip().upper() in ("TRUE", "1") else "OUT-of-AD"
            panels.append({
                "label": name,
                "smiles": p["Smiles"].strip(),
                "sd": sd,
                "note": "SilicoDock %.3f   |   CHEMPLP %s   |   LigandLock %s kcal/mol\n"
                        "SilicoScreen p=%.3f (%s)   |   pose %s"
                        % (sd, p["CHEMPLP_Score"], p["LigandLock_kcal_per_mol"],
                           float(p["SilicoScreen_Probability"]), ad,
                           r["top1_pose"].replace(".sdf", "")),
            })
    return panels


def main() -> int:
    panels = load()
    if not panels:
        print("no panels built - check the input paths")
        return 1

    # co-crystal first, then candidates by descending SilicoDock score
    ref = [p for p in panels if p["label"].startswith("6IQ")]
    cand = sorted([p for p in panels if not p["label"].startswith("6IQ")],
                  key=lambda p: -p["sd"])
    for i, p in enumerate(cand, 1):
        p["label"] = "%s   (rank %d)" % (p["label"], i)
    panels = ref + cand

    mols, legends = [], []
    for p in panels:
        m = Chem.MolFromSmiles(p["smiles"])
        if m is None:
            print("  FAILED to parse %s" % p["label"])
            return 1
        rdCoordGen.AddCoords(m)
        mols.append(m)
        legends.append("%s\n%s" % (p["label"], p["note"]))

    nrows = -(-len(mols) // NCOLS)
    d = rdMolDraw2D.MolDraw2DCairo(CELL[0] * NCOLS, CELL[1] * nrows,
                                   CELL[0], CELL[1])
    o = d.drawOptions()
    o.legendFontSize = 19
    o.legendFraction = 0.26
    o.bondLineWidth = 2
    o.addStereoAnnotation = True
    d.DrawMolecules(mols, legends=legends)
    d.FinishDrawing()

    png = os.path.join(HERE, "top17_7WVK_2D_structures.png")
    with open(png, "wb") as fh:
        fh.write(d.GetDrawingText())
    print("  -> %s  (%d panels, %dx%d)"
          % (os.path.basename(png), len(mols), CELL[0] * NCOLS, CELL[1] * nrows))

    try:
        from PIL import Image
        img = Image.open(png).convert("RGB")
        pdf = os.path.join(HERE, "top17_7WVK_2D_structures.pdf")
        img.save(pdf, "PDF", resolution=150.0)
        print("  -> %s" % os.path.basename(pdf))
    except Exception as exc:                                   # noqa: BLE001
        print("  (pdf not written: %s)" % exc)

    print("\nSilicoDock ranking:")
    for i, p in enumerate(panels):
        tag = "REF" if p["label"].startswith("6IQ") else "%3d" % i
        print("  %s  %-26s %.3f" % (tag, p["label"].split("   ")[0], p["sd"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())

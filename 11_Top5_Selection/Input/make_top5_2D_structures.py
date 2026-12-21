#!/usr/bin/env python3
r"""
make_top5_2D_structures.py
==========================
2D depictions of the five WDR5 (7WVK) candidates selected for MD simulation,
together with the co-crystal reference ligand 6IQ.

Reads Project5/md/input/selection_summary.csv, so the figure always matches
whatever was actually staged for MD.

Output  Project5/md/input/top5_7WVK_2D_structures.png / .pdf

Usage
    py -3 make_top5_2D_structures.py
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
INP  = os.path.join(HERE, "input")
SUMM = os.path.join(INP, "selection_summary.csv")

COCRYSTAL_SMILES = "Clc1c(S(=O)(=O)n2c3c(cccc3)nc2)cc(Cl)cc1"

# why each one is in the set
RATIONALE = {
    "S115":  "best of the main benzamide-piperazine series",
    "S1425": "pyridinone / CF3, imidazole - distinct scaffold",
    "S1594": "aryl sulfone + cyclohexyl ester - distinct scaffold",
    "S1215": "2-F-3,5-dimethylbenzamide, aminobutynyl - distinct scaffold",
    "S1285": "methoxy-CF3-pyrimidine core",
}

NCOLS = 3
CELL = (580, 480)


def main() -> int:
    if not os.path.exists(SUMM):
        print("missing %s - run make_md_inputs.py first" % SUMM)
        return 1

    rows = list(csv.DictReader(open(SUMM, newline="")))
    panels = []
    for r in rows:
        lig = r["Ligand"].strip()
        tag = r["Selection"].strip()
        if tag == "cocr":
            smi = COCRYSTAL_SMILES
            head = "6IQ   co-crystal reference"
            note = ("SilicoDock %.3f   |   CHEMPLP %s   |   LigandLock %s kcal/mol\n"
                    "SilicoDock pose %s   |   PDB 7WVK native ligand\n"
                    "LigandLock pose 5, ligand RMSD < 2 A - the screening threshold"
                    % (float(r["SilicoDock_top1"]), r["CHEMPLP"],
                       r["LigandLock_kcal_per_mol"], r["Pose"].replace(".sdf", "")))
        else:
            smi = r["Smiles"].strip()
            if not smi:
                print("  no SMILES for %s" % lig)
                return 1
            ad = "in-AD" if str(r["AD_Overall"]).strip().upper() in ("TRUE", "1") else "OUT-of-AD"
            head = "%s   (MD %s)" % (lig, tag)
            note = ("SilicoDock %.3f   |   CHEMPLP %s   |   LigandLock %s kcal/mol\n"
                    "SilicoScreen p=%.3f (%s)   |   pose %s\n%s"
                    % (float(r["SilicoDock_top1"]), r["CHEMPLP"],
                       r["LigandLock_kcal_per_mol"],
                       float(r["SilicoScreen_Probability"]), ad,
                       r["Pose"].replace(".sdf", ""),
                       RATIONALE.get(lig, "")))
        panels.append((head, note, smi))

    mols, legends = [], []
    for head, note, smi in panels:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            print("  FAILED to parse %s" % head)
            return 1
        rdCoordGen.AddCoords(m)
        mols.append(m)
        legends.append("%s\n%s" % (head, note))

    nrows = -(-len(mols) // NCOLS)
    d = rdMolDraw2D.MolDraw2DCairo(CELL[0] * NCOLS, CELL[1] * nrows,
                                   CELL[0], CELL[1])
    o = d.drawOptions()
    o.legendFontSize = 20
    o.legendFraction = 0.28
    o.bondLineWidth = 2
    o.addStereoAnnotation = True
    d.DrawMolecules(mols, legends=legends)
    d.FinishDrawing()

    png = os.path.join(INP, "top5_7WVK_2D_structures.png")
    with open(png, "wb") as fh:
        fh.write(d.GetDrawingText())
    print("  -> %s  (%d panels)" % (os.path.basename(png), len(mols)))

    try:
        from PIL import Image
        img = Image.open(png).convert("RGB")
        pdf = os.path.join(INP, "top5_7WVK_2D_structures.pdf")
        img.save(pdf, "PDF", resolution=150.0)
        print("  -> %s" % os.path.basename(pdf))
    except Exception as exc:                                   # noqa: BLE001
        print("  (pdf not written: %s)" % exc)
    return 0


if __name__ == "__main__":
    sys.exit(main())

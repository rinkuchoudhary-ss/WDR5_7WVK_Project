#!/usr/bin/env python3
r"""
make_md_inputs.py
=================
Collect the five MD candidates selected from the three-stage docking funnel,
plus the 7WVK co-crystal reference, and build receptor-ligand complexes.

Outputs (Project5/md/input/)
    <rank>_<ID>_<pose>.sdf          best SilicoDock pose, copied verbatim
    <rank>_<ID>_<pose>.pdb          same pose as PDB (LIG / chain Z)
    complexes/<rank>_<ID>_7WVK.pdb  receptor + that pose
    complexes/7WVK_cleaned.pdb      the apo receptor used for all complexes
    selection_summary.csv           every score behind the selection

Usage
    py -3 make_md_inputs.py
"""
from __future__ import annotations

import csv
import os
import shutil
import sys

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

P5   = r"C:\Users\ADMIN\Desktop\SilicoScientia\Urgent_project\Project5"
SD   = os.path.join(P5, "silicodock")
RANK = os.path.join(SD, "finalized_ranking_report.csv")
SCOR = os.path.join(SD, "input", "17_silicodock_input_scores.csv")
RECEPTOR = os.path.join(SD, "output_cocr", "7WVK_cleaned_clean.pdb")

OUT  = os.path.join(P5, "md", "input")
CPLX = os.path.join(OUT, "complexes")

# the five selected candidates, in the agreed order
SELECTED = ["S115", "S1425", "S1594", "S1215", "S1285"]
COCRYSTAL_ROW = "out_cocr"

# self-docking reference values for the 7WVK native ligand (6IQ).
# LigandLock: pose 5, the pose with ligand RMSD < 2 A - this is the -6.3
# threshold the whole funnel was filtered on.
COCRYSTAL_CHEMPLP = "-82.56"
COCRYSTAL_LIGANDLOCK = "-6.3"

LIG_RESNAME = "LIG"
LIG_CHAIN = "Z"
LIG_RESSEQ = 1


def pose_path(name: str, pose_file: str) -> str:
    folder = os.path.join(SD, "output_cocr") if name == COCRYSTAL_ROW \
        else os.path.join(SD, "output", name)
    return os.path.join(folder, pose_file)


def ligand_pdb_lines(sdf: str, start_serial: int) -> list:
    """Render an SDF pose as HETATM lines, element symbols preserved."""
    mol = Chem.MolFromMolFile(sdf, removeHs=False, sanitize=False)
    if mol is None:
        raise RuntimeError("could not read %s" % sdf)
    conf = mol.GetConformer()
    lines, counts = [], {}
    for i, atom in enumerate(mol.GetAtoms()):
        el = atom.GetSymbol()
        counts[el] = counts.get(el, 0) + 1
        aname = ("%s%d" % (el.upper(), counts[el]))[:4]
        p = conf.GetAtomPosition(i)
        lines.append(
            "HETATM%5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s"
            % (start_serial + i, aname, LIG_RESNAME, LIG_CHAIN, LIG_RESSEQ,
               p.x, p.y, p.z, 1.00, 0.00, el.upper().rjust(2))
        )
    return lines, mol.GetNumAtoms()


def main() -> int:
    for d in (OUT, CPLX):
        os.makedirs(d, exist_ok=True)

    if not os.path.exists(RECEPTOR):
        print("receptor not found: %s" % RECEPTOR)
        return 1

    rec = [l.rstrip("\n") for l in open(RECEPTOR)]
    rec_body = [l for l in rec if l.startswith(("ATOM", "TER"))]
    last_serial = max(int(l[6:11]) for l in rec_body if l.startswith("ATOM"))
    print("receptor: %s  (%d ATOM records, last serial %d)"
          % (os.path.basename(RECEPTOR),
             sum(1 for l in rec_body if l.startswith("ATOM")), last_serial))

    scores = {r["Ligand"].strip(): r for r in csv.DictReader(open(SCOR, newline=""))}
    ranking = {r["complex"].strip(): r for r in csv.DictReader(open(RANK, newline=""))}

    jobs = [("cocr", COCRYSTAL_ROW, "6IQ co-crystal reference")]
    jobs += [("%d" % i, n, "selected candidate") for i, n in enumerate(SELECTED, 1)]

    shutil.copy2(RECEPTOR, os.path.join(CPLX, "7WVK_cleaned.pdb"))

    summary = []
    for tag, name, note in jobs:
        rr = ranking.get(name)
        if rr is None:
            print("  !! %s absent from the ranking report" % name)
            return 1
        pose_file = rr["top1_pose"].strip()
        src = pose_path(name, pose_file)
        if not os.path.exists(src):
            print("  !! pose missing: %s" % src)
            return 1

        label = "6IQ" if name == COCRYSTAL_ROW else name
        stem = "%s_%s_%s" % (tag, label, pose_file.replace(".sdf", ""))

        # 1. the pose itself
        shutil.copy2(src, os.path.join(OUT, stem + ".sdf"))

        lig_lines, natoms = ligand_pdb_lines(src, last_serial + 1)
        with open(os.path.join(OUT, stem + ".pdb"), "w", newline="\n") as fh:
            fh.write("\n".join(lig_lines) + "\nEND\n")

        # 2. the complex
        cpath = os.path.join(CPLX, "%s_%s_7WVK.pdb" % (tag, label))
        with open(cpath, "w", newline="\n") as fh:
            fh.write("REMARK   1 WDR5 (PDB 7WVK) + %s, SilicoDock %s\n" % (label, pose_file))
            fh.write("REMARK   1 receptor %s\n" % os.path.basename(RECEPTOR))
            fh.write("\n".join(rec_body) + "\n")
            fh.write("\n".join(lig_lines) + "\nEND\n")

        sc = scores.get(name, {})
        summary.append({
            "Selection": tag, "Ligand": label, "Note": note,
            "SilicoDock_top1": rr["top1_score"], "Pose": pose_file,
            "CHEMPLP": sc.get("CHEMPLP_Score",
                              COCRYSTAL_CHEMPLP if name == COCRYSTAL_ROW else ""),
            "LigandLock_kcal_per_mol": sc.get("LigandLock_kcal_per_mol",
                                              COCRYSTAL_LIGANDLOCK if name == COCRYSTAL_ROW else ""),
            "SilicoScreen_Probability": sc.get("SilicoScreen_Probability", ""),
            "AD_Overall": sc.get("AD_Overall", ""),
            "Ligand_atoms": natoms,
            "Smiles": sc.get("Smiles", ""),
        })
        print("  %-5s %-6s %-11s  %2d atoms  SD %s" %
              (tag, label, pose_file, natoms, rr["top1_score"]))

    with open(os.path.join(OUT, "selection_summary.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)

    print("\nposes + pdb  -> %s" % OUT)
    print("complexes    -> %s" % CPLX)
    return 0


if __name__ == "__main__":
    sys.exit(main())

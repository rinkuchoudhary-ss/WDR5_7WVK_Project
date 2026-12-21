#!/usr/bin/env python3
"""
fix_protein.py
==============
Rebuild the missing side-chain atoms in the 7WVK receptor so that
`gmx pdb2gmx` can build a topology.

The crystal structure has two residues with unresolved side chains:
    SER A244  missing OG
    LYS A247  missing CE, NZ
pdb2gmx cannot build heavy atoms, so it aborts on the first one.

Deliberately does NOT add missing *residues* (whole unresolved loops) -
only missing atoms within residues that are present. Building a loop that
was never resolved would invent coordinates, so any chain break is reported
and left for a decision instead.

Hydrogens are not added: pdb2gmx -ignh generates them with the force field.

Run with the conda base python, which has openmm + pdbfixer:
    ~/miniconda3/bin/python fix_protein.py <in.pdb> <out.pdb>
"""
import sys

from pdbfixer import PDBFixer
from openmm.app import PDBFile


def main(argv):
    if len(argv) != 3:
        print(__doc__)
        return 2
    src, dst = argv[1], argv[2]

    fixer = PDBFixer(filename=src)

    # report chain breaks but do not build them
    fixer.findMissingResidues()
    gaps = dict(fixer.missingResidues)
    if gaps:
        print("chain gaps found (NOT rebuilt):")
        for key, names in gaps.items():
            print("  chain index %s, after residue %s : %s" % (key[0], key[1], names))
    else:
        print("chain gaps: none")
    fixer.missingResidues = {}

    fixer.findNonstandardResidues()
    if fixer.nonstandardResidues:
        print("non-standard residues: %s" % fixer.nonstandardResidues)

    fixer.findMissingAtoms()
    n_atoms = sum(len(v) for v in fixer.missingAtoms.values())
    print("\nresidues with missing heavy atoms: %d" % len(fixer.missingAtoms))
    for res, atoms in fixer.missingAtoms.items():
        print("  %s %s%s  <- %s"
              % (res.name, res.chain.id, res.id,
                 " ".join(a.name for a in atoms)))
    print("missing terminal atoms: %d" % len(fixer.missingTerminals))
    for res, atoms in fixer.missingTerminals.items():
        print("  %s %s%s  <- %s"
              % (res.name, res.chain.id, res.id, " ".join(atoms)))

    fixer.addMissingAtoms()
    print("\nrebuilt %d heavy atoms" % n_atoms)

    with open(dst, "w") as fh:
        PDBFile.writeFile(fixer.topology, fixer.positions, fh, keepIds=True)
    print("wrote %s" % dst)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

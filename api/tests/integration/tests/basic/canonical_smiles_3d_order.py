import os
import sys

sys.path.append(
    os.path.normpath(
        os.path.join(os.path.abspath(__file__), "..", "..", "..", "common")
    )
)
from env_indigo import *  # noqa

indigo = Indigo()


def reorder(molfile, perm, flipped_bonds):
    # perm[old] = new (0-based); bonds from flipped_bonds are written end first
    lines = molfile.splitlines()
    n_atoms = int(lines[3][:3])
    n_bonds = int(lines[3][3:6])
    atoms = lines[4 : 4 + n_atoms]
    bonds = lines[4 + n_atoms : 4 + n_atoms + n_bonds]
    new_atoms = [None] * n_atoms
    for old, new in enumerate(perm):
        new_atoms[new] = atoms[old]
    new_bonds = []
    for k, line in enumerate(bonds):
        a = perm[int(line[:3]) - 1] + 1
        b = perm[int(line[3:6]) - 1] + 1
        if k in flipped_bonds:
            a, b = b, a
        new_bonds.append("%3d%3d%s" % (a, b, line[6:]))
    rest = lines[4 + n_atoms + n_bonds :]
    return "\n".join(lines[:4] + new_atoms + new_bonds + rest) + "\n"


def swap(n, a, b):
    perm = list(range(n))
    perm[a], perm[b] = perm[b], perm[a]
    return perm


def reverse(n):
    return list(range(n - 1, -1, -1))


def rotate(n, k):
    return [(i + k) % n for i in range(n)]


print("*** 3D V2000 canonical SMILES and atom/bond order (issue 4163) ***")

cases = [
    (
        "issue_4163_heptadiene.mol",
        [
            ("swap atoms 1 and 12", swap(19, 0, 11), []),
            ("reversed atoms", reverse(19), []),
            ("rotated atoms, flipped bonds", rotate(19, 7), [0, 2, 4, 6]),
        ],
    ),
    (
        "issue_4163_arabitol.mol",
        [
            ("flip bond 3-5", list(range(22)), [3]),
            ("reversed atoms", reverse(22), []),
            ("rotated atoms, flipped bonds", rotate(22, 5), [1, 3, 5, 7]),
        ],
    ),
]

for name, variants in cases:
    f = open(joinPathPy("molecules/" + name, __file__))
    molfile = f.read()
    f.close()
    reference = indigo.loadMolecule(molfile).canonicalSmiles()
    print("%s: %s" % (name, reference))
    for label, perm, flipped in variants:
        smiles = indigo.loadMolecule(
            reorder(molfile, perm, flipped)
        ).canonicalSmiles()
        print(
            "  %s: %s %s"
            % (label, smiles, "same" if smiles == reference else "DIFFERENT")
        )

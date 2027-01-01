import os
import sys

sys.path.append(
    os.path.normpath(
        os.path.join(os.path.abspath(__file__), "..", "..", "..", "common")
    )
)
from env_indigo import Indigo  # noqa

indigo = Indigo()
# Without the fix the search does not finish in practical time; the option
# makes an old build fail with "automorphism search timeout" instead of hanging.
indigo.setOption("timeout", 20000)

print(
    "****** Issue #3690: layeredCode() freezes on a specific molecule ******"
)

# The molecule from the issue: 19 sulfate groups
issue_smiles = (
    "CC1OC(OC2C(OS(O)(=O)=O)C(O)C(CO)OC2OC2C(OS(O)(=O)=O)C(C)OC(OC3C(OS(O)(=O)=O)"
    "C(C)OC(OCC4OC(OC5C(OS(O)(=O)=O)C(OC(C)C5OS(O)(=O)=O)OCC5OC(OC6C(OS(O)(=O)=O)"
    "C(C)OC(OC7C(OS(O)(=O)=O)C(OC(COS(O)(=O)=O)C7O)OC7C(OS(O)(=O)=O)"
    "C(OC(=O)/C=C/CCCCCCCCCCCCC)C(OS(O)(=O)=O)C(O)C7O)C6O)C(O)C(OS(O)(=O)=O)"
    "C5OS(O)(=O)=O)C(OC(=O)CC(O)CCCCCCCCCCCCCCC)C(OS(O)(=O)=O)C4OS(O)(=O)=O)"
    "C3O)C2O)C(OC2OCC(OS(O)(=O)=O)C(OS(O)(=O)=O)C2O)C(OC2OC(COC(=O)"
    "/C=C/CCCCCCCCCCCCC)C(OS(O)(=O)=O)C(OS(O)(=O)=O)C2OC(=O)/C=C/CCCCCCCCCCCCC)"
    "C1OS(O)(=O)=O"
)


def layeredCode(mol):
    try:
        return mol.layeredCode()
    except Exception as e:
        return "error: %s" % (e,)


def reordered(mol, shift, reverse):
    # The same molecule with its atoms in another order
    mf = mol.molfile().split("\n")
    na = int(mf[3][0:3])
    nb = int(mf[3][3:6])
    atoms = mf[4 : 4 + na]
    bonds = mf[4 + na : 4 + na + nb]
    order = list(range(na))
    order = order[shift:] + order[:shift]
    if reverse:
        order.reverse()
    new_index = [0] * na
    for new, old in enumerate(order):
        new_index[old] = new
    lines = mf[:4] + [atoms[old] for old in order]
    for bond in bonds:
        a1 = new_index[int(bond[0:3]) - 1] + 1
        a2 = new_index[int(bond[3:6]) - 1] + 1
        lines.append("%3d%3d%s" % (a1, a2, bond[6:]))
    lines += mf[4 + na + nb :]
    return indigo.loadMolecule("\n".join(lines))


def check(name, smiles):
    mol = indigo.loadMolecule(smiles)
    code = layeredCode(mol)
    print("%s: %s" % (name, code))
    if code.startswith("error"):
        return
    mol.layout()
    same = True
    for i in range(1, 7):
        other = layeredCode(reordered(mol, i * 7, i % 2 == 0))
        if other != code:
            same = False
    print("  the same for 6 other atom orders: %s" % (same,))


check("issue #3690", issue_smiles)
check("12 sulfates", "C" + "C(OS(O)(=O)=O)" * 12 + "C")

# Molecules that worked before: their layered code must not change
controls = [
    ("caffeine", "CN1C=NC2=C1C(=O)N(C)C(=O)N2C"),
    ("4 sulfates", "C" + "C(OS(O)(=O)=O)" * 4 + "C"),
    ("8 carboxyls", "C" + "C(C(=O)O)" * 8 + "C"),
    ("taurine", "NCCS(O)(=O)=O"),
    ("citric acid", "OC(=O)CC(O)(CC(O)=O)C(O)=O"),
]
for name, smiles in controls:
    print("%s: %s" % (name, layeredCode(indigo.loadMolecule(smiles))))

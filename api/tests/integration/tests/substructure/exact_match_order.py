import os
import sys

sys.path.append(
    os.path.normpath(
        os.path.join(os.path.abspath(__file__), "..", "..", "..", "common")
    )
)
from env_indigo import Indigo, joinPathPy  # noqa

indigo = Indigo()


def check(name, first, second, flags_list):
    for flags in flags_list:
        direct = indigo.exactMatch(first, second, flags) is not None
        opposite = indigo.exactMatch(second, first, flags) is not None
        print(
            "%s flags='%s': direct %s, opposite %s"
            % (name, flags, direct, opposite)
        )


def layout_copy(mol):
    copy = mol.clone()
    copy.layout()
    return indigo.loadMolecule(copy.molfile())


print("*** 3910 exactMatch() does not depend on the order of arguments ***")

issue_flags = ["", "ALL", "STE", "NONE", "ELE", "MAS", "FRA", "TAU"]
mol = indigo.loadMoleculeFromFile(
    joinPathPy("molecules/exact_match_order.mol", __file__)
)
smiles_mol = indigo.loadMolecule(
    "C1[C@@H]([C@H](O[C@H]1N2C=C(C(=O)NC2=O)F)CO)O"
)
check("issue molfile vs SMILES", mol, smiles_mol, issue_flags)
other = indigo.loadMolecule("C1[C@H]([C@H](O[C@H]1N2C=C(C(=O)NC2=O)F)CO)O")
check("issue molfile vs epimer", mol, other, ["", "NONE"])

for smiles in ("C1CC=CCC1", "CC1=CCCCC1", "C1=CC(=O)NC(=O)N1"):
    ring = indigo.loadMolecule(smiles)
    check("%s from molfile vs SMILES" % smiles, layout_copy(ring), ring, [""])

pairs = [
    ("C/C=C/C", "CC=CC"),
    ("C/C=C/C", "C/C=C\\C"),
    ("C/C=C/C", "C/C=C/C"),
    ("C[C@H](O)N", "CC(O)N"),
    ("C[C@H](O)N", "C[C@@H](O)N"),
    ("C1CCC/C=C/CCC1", "C1CCC/C=C\\CCC1"),
]
for first, second in pairs:
    check(
        "%s vs %s" % (first, second),
        indigo.loadMolecule(first),
        indigo.loadMolecule(second),
        ["", "NONE"],
    )

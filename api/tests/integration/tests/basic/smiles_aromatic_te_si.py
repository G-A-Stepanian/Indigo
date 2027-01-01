import os
import sys

sys.path.append(
    os.path.normpath(
        os.path.join(os.path.abspath(__file__), "..", "..", "..", "common")
    )
)
from env_indigo import *  # noqa

indigo = Indigo()

print("*** SMILES round-trip of aromatic rings (issue 4155) ***")

cases = [
    ("tellurophene", "[Te]1C=CC=C1"),
    ("silabenzene", "c1cc[siH]cc1"),
    ("thiophene", "s1cccc1"),
    ("selenophene", "[se]1cccc1"),
]

for name, smiles in cases:
    mol = indigo.loadMolecule(smiles)
    mol.aromatize()
    formula = mol.grossFormula()
    bonds = mol.countBonds()
    print("%s: %s, %d bonds" % (name, formula, bonds))
    for label, text in (
        ("canonical", mol.canonicalSmiles()),
        ("smiles", mol.smiles()),
    ):
        reloaded = indigo.loadMolecule(text)
        same = (
            reloaded.grossFormula() == formula
            and reloaded.countBonds() == bonds
        )
        reloaded.dearomatize()
        print(
            "  %s %s -> %s, %d bonds, %s, dearomatized %s"
            % (
                label,
                text,
                reloaded.grossFormula(),
                reloaded.countBonds(),
                "same" if same else "CHANGED",
                reloaded.smiles(),
            )
        )

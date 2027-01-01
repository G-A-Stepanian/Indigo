import os
import sys

sys.path.append(
    os.path.normpath(
        os.path.join(os.path.abspath(__file__), "..", "..", "..", "common")
    )
)
from env_indigo import Indigo  # noqa

indigo = Indigo()

print("*** 4108 molfile header with two or four lines ***")

CTAB = (
    "  3  2  0  0  0  0  0  0  0  0999 V2000\n"
    "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    0.8660    0.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    1.7321    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "  1  2  1  0  0  0  0\n"
    "  2  3  1  0  0  0  0\n"
    "M  END\n"
)
CTAB3000 = (
    "  0  0  0     0  0            999 V3000\n"
    "M  V30 BEGIN CTAB\n"
    "M  V30 COUNTS 3 2 0 0 0\n"
    "M  V30 BEGIN ATOM\n"
    "M  V30 1 C 0.0 0.0 0.0 0\n"
    "M  V30 2 C 0.866 0.5 0.0 0\n"
    "M  V30 3 O 1.7321 0.0 0.0 0\n"
    "M  V30 END ATOM\n"
    "M  V30 BEGIN BOND\n"
    "M  V30 1 1 1 2\n"
    "M  V30 2 1 2 3\n"
    "M  V30 END BOND\n"
    "M  V30 END CTAB\n"
    "M  END\n"
)

cases = [
    ("original", "Ethanol\n  Ketcher\n\n" + CTAB),
    ("first line missing", "  Ketcher\n\n" + CTAB),
    ("empty line on top", "\nEthanol\n  Ketcher\n\n" + CTAB),
    ("first line missing, empty line on top", "\n  Ketcher\n\n" + CTAB),
    ("empty header", "\n\n\n" + CTAB),
    ("V3000 original", "Ethanol\n  Ketcher\n\n" + CTAB3000),
    ("V3000 first line missing", "  Ketcher\n\n" + CTAB3000),
    ("V3000 empty line on top", "\nEthanol\n  Ketcher\n\n" + CTAB3000),
]


def show(label, load):
    try:
        mol = load()
        print("%s: %s name='%s'" % (label, mol.smiles(), mol.name()))
    except Exception as e:
        print("%s: error: %s" % (label, str(e)))


for label, text in cases:
    show(label, lambda: indigo.loadMolecule(text))
    show(label + " (query)", lambda: indigo.loadQueryMolecule(text))

sdf = (
    "  Ketcher\n\n"
    + CTAB
    + "$$$$\n"
    + "Ethanol\n  Ketcher\n\n"
    + CTAB
    + "$$$$\n"
)
for i, mol in enumerate(indigo.iterateSDF(indigo.loadString(sdf))):
    show("SDF record %d" % (i + 1), lambda: mol.clone())

rxn = (
    "$RXN\n\n  Ketcher\n\n  1  1\n$MOL\nEthanol\n  Ketcher\n\n"
    + CTAB
    + "$MOL\nEthanol\n  Ketcher\n\n"
    + CTAB
)
show("RXN", lambda: indigo.loadReaction(rxn))

show("empty input", lambda: indigo.loadMolecule(""))
show("garbage", lambda: indigo.loadMolecule("not a molfile\nat all\n"))

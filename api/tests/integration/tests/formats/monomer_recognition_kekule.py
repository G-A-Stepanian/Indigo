import json
import os
import sys

sys.path.append(
    os.path.normpath(
        os.path.join(os.path.abspath(__file__), "..", "..", "..", "common")
    )
)
from env_indigo import Indigo, joinPathPy  # noqa

print(
    "*** Issue #4151: monomer recognition with another Kekule form of the ring ***"
)

indigo = Indigo()
lib = indigo.loadMonomerLibraryFromFile(
    os.path.join(joinPathPy("ref/", __file__), "monomer_library.ket")
)

# Adenine as an RNA base superatom (CLASS=BASE, LABEL=A) with a leaving H.
# Bonds 1-6 (the six-membered ring) are in the opposite Kekule form to the
# library template "A___Adenine".
ADENINE = """
  -INDIGO-12242618462D

  0  0  0  0  0  0  0  0  0  0  0 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 11 12 2 0 0
M  V30 BEGIN ATOM
M  V30 1 N 12.637 -9.259 0.0 0
M  V30 2 C 12.637 -10.259 0.0 0
M  V30 3 C 13.503 -10.759 0.0 0
M  V30 4 C 14.369 -10.259 0.0 0
M  V30 5 N 14.369 -9.259 0.0 0
M  V30 6 C 13.503 -8.759 0.0 0
M  V30 7 N 13.295 -11.737 0.0 0
M  V30 8 C 12.3 -11.841 0.0 0
M  V30 9 N 11.893 -10.928 0.0 0
M  V30 10 N 15.235 -10.759 0.0 0
M  V30 11 H 10.915 -10.72 0.0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 6 1
M  V30 2 2 1 2
M  V30 3 1 2 3
M  V30 4 2 3 4
M  V30 5 1 4 5
M  V30 6 2 5 6
M  V30 7 1 2 9
M  V30 8 1 9 8
M  V30 9 2 8 7
M  V30 10 1 7 3
M  V30 11 1 4 10
M  V30 12 1 9 11
M  V30 END BOND
M  V30 BEGIN SGROUP
M  V30 1 SUP 1 ATOMS=(1 11) XBONDS=(1 12) BRKXYZ=(9 0.489000 -0.104000 0.0000-
M  V30 00 0.000000 0.000000 0.000000 0.000000 0.000000 0.000000) LABEL=H CLAS-
M  V30 S=LGRP
M  V30 2 SUP 2 ATOMS=(10 1 2 3 4 5 6 7 8 9 10) XBONDS=(1 12) BRKXYZ=(9 -0.489-
M  V30 000 0.104000 0.000000 0.000000 0.000000 0.000000 0.000000 0.000000 0.0-
M  V30 00000) LABEL=A CLASS=BASE ESTATE=E SAP=(3 9 11 Al) NATREPLACE=BASE/A
M  V30 END SGROUP
M  V30 END CTAB
M  END
"""

RING_BONDS = [(1, 6, 1), (2, 1, 2), (3, 2, 3), (4, 3, 4), (5, 4, 5), (6, 5, 6)]


def other_kekule(molfile):
    for idx, a, b in RING_BONDS:
        for order in (1, 2):
            old = "M  V30 %d %d %d %d\n" % (idx, order, a, b)
            if old in molfile:
                new = "M  V30 %d %d %d %d\n" % (idx, 3 - order, a, b)
                molfile = molfile.replace(old, new)
                break
    return molfile


cases = [
    ("swapped Kekule form (issue)", ADENINE),
    ("library Kekule form", other_kekule(ADENINE)),
    # controls: no library template matches, a template is made from the S-group
    (
        "control: label G for the adenine structure",
        ADENINE.replace("LABEL=A CLASS=BASE", "LABEL=G CLASS=BASE").replace(
            "NATREPLACE=BASE/A", "NATREPLACE=BASE/G"
        ),
    ),
    (
        "control: N10 replaced by O",
        ADENINE.replace("M  V30 10 N 15.235", "M  V30 10 O 15.235"),
    ),
]

kets = {}
for name, molfile in cases:
    print(name)
    try:
        mol = indigo.loadMoleculeWithLib(molfile, lib)
        ket = json.loads(mol.json())
        kets[name] = ket
        for node in ket["root"]["nodes"]:
            item = ket[node["$ref"]]
            if item.get("type") == "monomer":
                print(
                    "  %s: alias %s, template %s"
                    % (node["$ref"], item["alias"], item["templateId"])
                )
            else:
                print("  %s: %d atoms" % (node["$ref"], len(item["atoms"])))
    except Exception as e:
        print("  error: %s" % (e,))

if "swapped Kekule form (issue)" in kets and "library Kekule form" in kets:
    print(
        "both Kekule forms give the same KET: %s"
        % (kets["swapped Kekule form (issue)"] == kets["library Kekule form"])
    )

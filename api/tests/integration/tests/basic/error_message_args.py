import os
import sys

sys.path.append(
    os.path.normpath(
        os.path.join(os.path.abspath(__file__), "..", "..", "..", "common")
    )
)
from env_indigo import *  # noqa

indigo = Indigo()

print("*** Error messages name the atom and the bond type (issue 3992) ***")

cases = [
    ("molecule", "issue_3992_hydrogen_count.cml"),
    ("query", "issue_3992_unknown_bond_type.cml"),
]

for kind, name in cases:
    path = joinPathPy("molecules/" + name, __file__)
    # Loaded twice: a value taken from outside the arguments differs between the calls
    for attempt in range(2):
        try:
            if kind == "query":
                indigo.loadQueryMoleculeFromFile(path)
            else:
                indigo.loadMoleculeFromFile(path)
            print("%s %s: loaded" % (kind, name))
        except IndigoException as e:
            print("%s %s: %s" % (kind, name, getIndigoExceptionText(e)))

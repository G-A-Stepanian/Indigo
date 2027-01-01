import os
import sys

sys.path.append(
    os.path.normpath(
        os.path.join(os.path.abspath(__file__), "..", "..", "..", "common")
    )
)
from common.util import compare_diff  # noqa
from env_indigo import Indigo, joinPathPy  # noqa

indigo = Indigo()
indigo.setOption("json-saving-pretty", True)
indigo.setOption("json-use-native-precision", True)
indigo.setOption("json-set-native-precision", 3)
indigo.setOption("molfile-saving-skip-date", True)

print("*** 4116 R-group member coordinates with an empty core ***")

root = joinPathPy("molecules/", __file__)
ref_path = joinPathPy("ref/", __file__)

for name in (
    "rgroup_empty_core",
    "rgroup_empty_core_v3000",
    "rgroup_with_core",
    "rgroup_empty_core_nocoords",
):
    print("*** %s ***" % name)
    mol = indigo.loadMoleculeFromFile(os.path.join(root, name + ".mol"))
    compare_diff(ref_path, name + ".ket", mol.json())
    print(mol.smiles())

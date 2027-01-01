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

print("*** 4111 R-group atom in several R-groups read from KET ***")

root = joinPathPy("molecules/", __file__)
ref_path = joinPathPy("ref/", __file__)

for name in ("ket_rgroup_two", "ket_rgroup_three", "ket_rgroup_order"):
    print("*** %s ***" % name)
    mol = indigo.loadMoleculeFromFile(os.path.join(root, name + ".ket"))
    compare_diff(ref_path, name + ".ket", mol.json())
    for mode in ("2000", "3000"):
        indigo.setOption("molfile-saving-mode", mode)
        molfile = mol.molfile()
        compare_diff(ref_path, "%s_%s.mol" % (name, mode), molfile)
        back = indigo.loadMolecule(molfile)
        compare_diff(ref_path, "%s_%s_back.ket" % (name, mode), back.json())
    indigo.setOption("molfile-saving-mode", "auto")

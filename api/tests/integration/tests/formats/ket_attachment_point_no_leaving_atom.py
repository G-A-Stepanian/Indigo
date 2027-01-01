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
indigo.setOption("molfile-saving-skip-date", True)

print("*** 4119 superatom attachment point without a leaving atom ***")

root = joinPathPy("molecules/", __file__)
ref_path = joinPathPy("ref/", __file__)

for name in (
    "ket_ap_no_leaving_two",
    "ket_ap_no_leaving_swapped",
    "ket_ap_no_leaving_three",
    "ket_ap_no_leaving_three_tail",
):
    print("*** %s ***" % name)
    mol = indigo.loadMoleculeFromFile(os.path.join(root, name + ".ket"))
    compare_diff(ref_path, name + ".ket", mol.json())
    for mode in ("2000", "3000"):
        indigo.setOption("molfile-saving-mode", mode)
        compare_diff(ref_path, "%s_%s.mol" % (name, mode), mol.molfile())
    indigo.setOption("molfile-saving-mode", "auto")

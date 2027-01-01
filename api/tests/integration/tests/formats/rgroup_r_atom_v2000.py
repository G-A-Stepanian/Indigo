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

print("*** 4112 R atom of a V2000 molfile ***")

root = joinPathPy("molecules/", __file__)
ref_path = joinPathPy("ref/", __file__)

for name in ("rgroup_r_atom_v2000", "rgroup_r_atoms_v2000"):
    print("*** %s ***" % name)
    mol = indigo.loadMoleculeFromFile(os.path.join(root, name + ".mol"))
    ket = mol.json()
    compare_diff(ref_path, name + ".ket", ket)
    try:
        back = indigo.loadMolecule(ket)
        compare_diff(ref_path, name + "_back.ket", back.json())
        indigo.setOption("molfile-saving-mode", "2000")
        compare_diff(ref_path, name + "_back.mol", back.molfile())
        indigo.setOption("molfile-saving-mode", "auto")
        back.layout()
        print("layout: ok")
    except Exception as e:
        print("error: %s" % str(e))

import os
import sys

sys.path.append(
    os.path.normpath(
        os.path.join(os.path.abspath(__file__), "..", "..", "..", "common")
    )
)
from common.util import compare_diff  # noqa
from env_indigo import Indigo, joinPathPy  # noqa

ref_path = joinPathPy("ref/", __file__)

print("*** 4156 standardize-fix-direction-wedge-bonds: wedge end ***")


def check(indigo, name, mol):
    before = mol.canonicalSmiles()
    indigo.setOption("standardize-fix-direction-wedge-bonds", True)
    mol.standardize()
    wedges = []
    for bond in mol.iterateBonds():
        if bond.bondStereo() in (5, 6):
            wedges.append(
                "%d-%d %s"
                % (
                    bond.source().index() + 1,
                    bond.destination().index() + 1,
                    "up" if bond.bondStereo() == 5 else "down",
                )
            )
    print("%s wedges: %s" % (name, ", ".join(wedges)))
    molfile = mol.molfile()
    compare_diff(ref_path, name + ".mol", molfile)
    try:
        same = indigo.loadMolecule(molfile).canonicalSmiles() == before
        print("%s same molecule after reloading: %s" % (name, same))
    except Exception as e:
        print("%s error: %s" % (name, e))


cholesterol = {
    "standardize_wedge_cholesterol_c20_first": "CC(C)CCC[C@@H](C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C",
    "standardize_wedge_cholesterol_c17_first": "[C@H]1([C@H](C)CCCC(C)C)CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
}
for name in sorted(cholesterol):
    indigo = Indigo()
    indigo.setOption("molfile-saving-skip-date", True)
    mol = indigo.loadMolecule(cholesterol[name])
    mol.layout()
    check(indigo, name, mol)

indigo = Indigo()
indigo.setOption("molfile-saving-skip-date", True)
mol = indigo.loadMoleculeFromFile(
    joinPathPy("molecules/standardize_wedge_ring.mol", __file__)
)
check(indigo, "standardize_wedge_ring", mol)

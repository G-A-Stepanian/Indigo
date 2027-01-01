import os
import sys

sys.path.append(
    os.path.normpath(
        os.path.join(os.path.abspath(__file__), "..", "..", "..", "common")
    )
)
from env_indigo import Indigo, joinPathPy  # noqa

print(
    "*** Issue #3869: expandedMonomersToAtoms() on HELM with ambiguous monomers ***"
)

indigo = Indigo()
indigo.setOption("ignore-stereochemistry-errors", True)

lib = indigo.loadMonomerLibraryFromFile(
    os.path.join(joinPathPy("ref/", __file__), "monomer_library.ket")
)

# An ambiguous monomer ("(E,[dE])" is a list, "(E+[dE])" a mixture) has no
# structure of its own, so it stays a monomer; the other monomers are expanded.
cases = [
    "PEPTIDE1{[ac].(E,[dE])}$$$$V2.0",  # from the issue
    "PEPTIDE1{(E,[dE]).A}$$$$V2.0",
    "PEPTIDE1{A.(E+[dE]).G}$$$$V2.0",
    "PEPTIDE1{[ac].E}$$$$V2.0",  # no ambiguous monomer
]


def describe(mol):
    monomers = 0
    for atom in mol.iterateAtoms():
        if atom.isTemplateAtom():
            monomers += 1
    return "%d atoms, %d bonds, %d monomers" % (
        mol.countAtoms(),
        mol.countBonds(),
        monomers,
    )


for helm in cases:
    print(helm)
    try:
        doc = indigo.loadHelm(helm, lib)
        print("  document: %s" % describe(doc.expandedMonomersToAtoms()))
        mol = indigo.loadMolecule(doc.json())
        expanded = mol.expandedMonomersToAtoms()
        print("  molecule: %s" % describe(expanded))
        indigo.loadMolecule(expanded.json())
        print("  expanded molecule saves and loads as KET")
    except Exception as e:
        print("  error: %s" % (e,))

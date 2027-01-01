import os
import sys

sys.path.append(
    os.path.normpath(
        os.path.join(os.path.abspath(__file__), "..", "..", "..", "common")
    )
)
from env_indigo import Indigo  # noqa

indigo = Indigo()
# Without the fix the search does not finish in practical time; the option
# makes an old build fail with "automorphism search timeout" instead of hanging.
indigo.setOption("timeout", 20000)

print(
    "****** Issue #3941: canonicalSmiles() on many equivalent disconnected components ******"
)

# PubChem CID 157432142 from the issue: 19 components, stereoisomers of three
# connectivities (5, 7 and 7 components)
components = [
    "CC(C)(C)[C@@H]1CCCCC[C@H]1C(C)(C)C",
    "CC(C)(C)[C@@H]1CCCCC[C@H]1C(C)(C)C",
    "CC(C)(C)[C@@H]1CCCCC[C@@H]1C(C)(C)C",
    "CC(C)(C)[C@H]1CCCCC[C@@H]1C(C)(C)C",
    "CC(C)(C)[C@H]1CCCCC[C@@H]1C(C)(C)C",
    "CC(C)(C)[C@@H]1CCCC[C@H]1C(C)(C)C",
    "CC(C)(C)[C@@H]1CCCC[C@H]1C(C)(C)C",
    "CC(C)(C)[C@@H]1CCCC[C@H]1C(C)(C)C",
    "CC(C)(C)[C@@H]1CCCC[C@@H]1C(C)(C)C",
    "CC(C)(C)[C@H]1CCCC[C@@H]1C(C)(C)C",
    "CC(C)(C)[C@H]1CCCC[C@@H]1C(C)(C)C",
    "CC(C)(C)[C@H]1CCCC[C@@H]1C(C)(C)C",
    "CC(C)(C)[C@@H]1CCC[C@H]1C(C)(C)C",
    "CC(C)(C)[C@@H]1CCC[C@H]1C(C)(C)C",
    "CC(C)(C)[C@@H]1CCC[C@H]1C(C)(C)C",
    "CC(C)(C)[C@@H]1CCC[C@@H]1C(C)(C)C",
    "CC(C)(C)[C@H]1CCC[C@@H]1C(C)(C)C",
    "CC(C)(C)[C@H]1CCC[C@@H]1C(C)(C)C",
    "CC(C)(C)[C@H]1CCC[C@@H]1C(C)(C)C",
]

# Two enantiomers of trans-1,2-di-tert-butylcyclopentane, n copies of each
enantiomers = [
    "CC(C)(C)[C@@H]1CCC[C@H]1C(C)(C)C",
    "CC(C)(C)[C@H]1CCC[C@@H]1C(C)(C)C",
]


def canonical(smiles):
    try:
        return indigo.loadMolecule(smiles).canonicalSmiles()
    except Exception as e:
        return "error: %s" % (e,)


def componentsOf(smiles):
    # Canonical SMILES of every component taken alone, sorted
    result = []
    for part in smiles.split("."):
        result.append(indigo.loadMolecule(part).canonicalSmiles())
    result.sort()
    return result


cano = canonical(".".join(components))
print("CID 157432142: %s" % cano)
if not cano.startswith("error"):
    print(
        "  same components as the input: %s"
        % (componentsOf(cano) == componentsOf(".".join(components)))
    )

    # The result must not depend on the order of the components
    results = {}
    for shift in range(1, len(components)):
        rotated = components[shift:] + components[:shift]
        if shift % 2 == 0:
            rotated.reverse()
        results[canonical(".".join(rotated))] = True
    print(
        "  the same for %d other component orders: %s"
        % (len(components) - 1, list(results.keys()) == [cano])
    )

for n in [4, 8]:
    smiles = ".".join([enantiomers[0]] * n + [enantiomers[1]] * n)
    cano = canonical(smiles)
    if cano.startswith("error"):
        print("%d + %d enantiomers: %s" % (n, n, cano))
    else:
        mixed = ".".join(
            [enantiomers[i % 2] for i in range(2 * n)]
        )  # other order
        print(
            "%d + %d enantiomers: same components %s, order-independent %s"
            % (
                n,
                n,
                componentsOf(cano) == componentsOf(smiles),
                canonical(mixed) == cano,
            )
        )

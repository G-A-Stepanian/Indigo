/****************************************************************************
 * Copyright (C) from 2009 to Present EPAM Systems.
 *
 * This file is part of Indigo toolkit.
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 * http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 ***************************************************************************/

#include "molecule/molecule_inchi_component.h"

#include <algorithm>
#include <cmath>

#include "graph/automorphism_search.h"
#include "molecule/elements.h"

using namespace indigo;
using namespace indigo::MoleculeInChILayers;

// Code for debug
void (*dbg_handle_canonical_component_cb)(const Molecule& cano_component);

void MoleculeInChICompoment::construct(Molecule& original_component)
{
    // Array with all layers
    AbstractLayer* layers[] = {&main_layer_formula, &main_layer_connections, &hydrogens_layer, &cistrans_stereochemistry_layer, &tetra_stereochemistry_layer};

    // Do we really need this code?
    // The results will be owerwritten later...
    // Construct layers for original molecule
    for (int i = 0; i < NELEM(layers); i++)
        layers[i]->construct(original_component);

    // Construct canonical molecule
    _getCanonicalMolecule(original_component, mol);

    // Reconstruct layers for canonical molecule
    for (int i = 0; i < NELEM(layers); i++)
        layers[i]->construct(mol);
}

void MoleculeInChICompoment::getCanonicalOrdering(Molecule& source_mol, Array<int>& mapping)
{
    QS_DEF(Array<int>, ignored);
    ignored.clear_resize(source_mol.vertexEnd());
    ignored.zerofill();
    for (int i = source_mol.vertexBegin(); i < source_mol.vertexEnd(); i = source_mol.vertexNext(i))
        if (source_mol.getAtomNumber(i) == ELEM_H && source_mol.getVertex(i).degree() == 1)
            ignored[i] = 1;

    AutomorphismSearch as;
    as.getcanon = true;
    as.compare_vertex_degree_first = false;
    as.refine_reverse_degree = true;
    as.refine_by_sorted_neighbourhood = true;
    as.ignored_vertices = ignored.ptr();
    as.cb_vertex_cmp = _cmpVertex;
    as.cb_compare_mapped = _cmpMappings;
    as.cb_check_automorphism = _checkAutomorphism;
    as.context = (void*)this;

    as.process(source_mol);

    as.getCanonicalNumbering(mapping);
}

int MoleculeInChICompoment::cmpVertex(Graph& graph, int v1, int v2, const void* context)
{
    return _cmpVertex(graph, v1, v2, context);
}

void MoleculeInChICompoment::_getCanonicalMolecule(Molecule& source_mol, Molecule& cano_mol)
{
    QS_DEF(Array<int>, ignored);
    ignored.clear_resize(source_mol.vertexEnd());
    ignored.zerofill();
    for (int i = source_mol.vertexBegin(); i < source_mol.vertexEnd(); i = source_mol.vertexNext(i))
        if (source_mol.getAtomNumber(i) == ELEM_H && source_mol.getVertex(i).degree() == 1)
            ignored[i] = 1;

    AutomorphismSearch as;
    as.getcanon = true;
    as.compare_vertex_degree_first = false;
    as.refine_reverse_degree = true;
    as.refine_by_sorted_neighbourhood = true;
    as.ignored_vertices = ignored.ptr();
    as.cb_vertex_cmp = _cmpVertexWithHydrogens;
    as.cb_compare_mapped = _cmpMappings;
    as.cb_check_automorphism = _checkAutomorphism;
    as.context = (void*)this;

    _split_by_hydrogens = _needsHydrogenSplit(source_mol, ignored.ptr());
    as.process(source_mol);
    _split_by_hydrogens = false;

    QS_DEF(Array<int>, canonical_order);
    as.getCanonicalNumbering(canonical_order);
    // for (int i = 0; i < canonical_order.size(); ++i)
    // {
    //     printf("%d ", canonical_order[i]);
    // }
    // printf("\n");

    cano_mol.makeSubmolecule(source_mol, canonical_order, NULL);

    if (dbg_handle_canonical_component_cb != NULL)
        dbg_handle_canonical_component_cb(cano_mol);
}

int MoleculeInChICompoment::_cmpVertex(Graph& graph, int v1, int v2, const void* /* context */)
{
    Molecule& mol = (Molecule&)graph;

    const Array<int>& atom_lables_ranks = MoleculeInChIUtils::getLexSortedAtomLablesRanks();

    int ret = atom_lables_ranks[mol.getAtomNumber(v1)] - atom_lables_ranks[mol.getAtomNumber(v2)];
    if (ret != 0)
        return ret;

    // Compare number of bonds
    int bonds_1 = graph.getVertex(v1).degree(); // + a1.implicit_h;
    int bonds_2 = graph.getVertex(v2).degree(); // + a2.implicit_h;

    ret = bonds_1 - bonds_2;
    if (ret != 0)
        return ret;

    return 0;
}

int MoleculeInChICompoment::_cmpVertexWithHydrogens(Graph& graph, int v1, int v2, const void* context)
{
    int ret = _cmpVertex(graph, v1, v2, context);
    if (ret != 0 || !((const MoleculeInChICompoment*)context)->_split_by_hydrogens)
        return ret;

    // _checkAutomorphism rejects every mapping that moves hydrogens, so atoms
    // with different hydrogen counts are never equivalent.
    Molecule& mol = (Molecule&)graph;
    return mol.getImplicitH_NoThrow(v1, 0) - mol.getImplicitH_NoThrow(v2, 0);
}

static bool _isTerminal(Molecule& mol, int v, const int* ignored)
{
    const Vertex& vertex = mol.getVertex(v);
    int degree = 0;
    for (int i = vertex.neiBegin(); i != vertex.neiEnd(); i = vertex.neiNext(i))
        if (!ignored[vertex.neiVertex(i)])
            degree++;
    return degree == 1;
}

bool MoleculeInChICompoment::_needsHydrogenSplit(Molecule& mol, const int* ignored)
{
    // _cmpVertex compares only the element and the degree. Terminal neighbours of
    // one atom that are equal by it but have different hydrogen counts (the OH and
    // the two =O of a sulfate, the OH and =O of a carboxyl) cannot be told apart by
    // refinement and are separated only when whole mappings are compared, so the
    // search tries every arrangement of them: the
    // product over such groups of n! / (n1! * n2! * ...). It is 3 for a sulfate,
    // so the search grows as 3^k (#3690: 10 sulfates take seconds, 12 do not
    // finish in 20 s). Splitting these atoms by hydrogen count removes the
    // growth but gives another canonical numbering, so it is done only when the
    // product reaches 2^17: smaller molecules keep their layered code.
    const double limit = 17;
    double log2_arrangements = 0;
    QS_DEF(Array<int>, group);
    QS_DEF(Array<int>, used);

    for (int v = mol.vertexBegin(); v != mol.vertexEnd(); v = mol.vertexNext(v))
    {
        if (ignored[v])
            continue;

        const Vertex& vertex = mol.getVertex(v);
        used.clear_resize(vertex.degree());
        used.zerofill();

        int k = 0;
        for (int i = vertex.neiBegin(); i != vertex.neiEnd(); i = vertex.neiNext(i), k++)
        {
            if (used[k] || ignored[vertex.neiVertex(i)] || !_isTerminal(mol, vertex.neiVertex(i), ignored))
                continue;

            // Neighbours equal to this one by _cmpVertex: their hydrogen counts
            group.clear();
            int l = k;
            for (int j = i; j != vertex.neiEnd(); j = vertex.neiNext(j), l++)
            {
                int u = vertex.neiVertex(j);
                if (used[l] || ignored[u] || !_isTerminal(mol, u, ignored) || _cmpVertex(mol, vertex.neiVertex(i), u, nullptr) != 0)
                    continue;
                used[l] = 1;
                group.push(mol.getImplicitH_NoThrow(u, 0));
            }
            if (group.size() < 2)
                continue;

            // log2 of n! / (n1! * n2! * ...)
            std::sort(group.ptr(), group.ptr() + group.size());
            int same = 0;
            for (int g = 0; g < group.size(); g++)
            {
                same = (g > 0 && group[g] == group[g - 1]) ? same + 1 : 1;
                log2_arrangements += std::log2((double)(g + 1) / same);
            }
        }
        if (log2_arrangements >= limit)
            return true;
    }
    return false;
}

int MoleculeInChICompoment::_cmpVertexStereo(Molecule& mol, int v1, int v2, const void* /* context */)
{
    // TODO: Implement as in InChI
    int diff = mol.stereocenters.getType(v1) - mol.stereocenters.getType(v2);
    if (diff != 0)
        return diff;

    return 0;
}

bool MoleculeInChICompoment::_checkAutomorphism(Graph& graph, const Array<int>& mapping, const void* context)
{
    Molecule& mol = (Molecule&)graph;

    // Check bond mapping
    for (int e_idx = mol.edgeBegin(); e_idx != mol.edgeEnd(); e_idx = mol.edgeNext(e_idx))
    {
        const Edge& edge = mol.getEdge(e_idx);

        if (mapping[edge.beg] == -1 || mapping[edge.end] == -1)
            continue;

        int mapped_idx = mol.findEdgeIndex(mapping[edge.beg], mapping[edge.end]);

        if (mapped_idx == -1)
            return false;

        if (mol.getBondOrder(e_idx) != mol.getBondOrder(mapped_idx))
            return false;
    }

    MoleculeInChICompoment& self = *(MoleculeInChICompoment*)context;

    if (!self.hydrogens_layer.checkAutomorphism(mapping))
        return false;
    if (!self.cistrans_stereochemistry_layer.checkAutomorphism(mapping))
        return false;
    if (!self.tetra_stereochemistry_layer.checkAutomorphism(mapping))
        return false;

    return true;
}

int MoleculeInChICompoment::_cmpMappings(Graph& graph, const Array<int>& mapping1, const Array<int>& mapping2, const void* context)
{
    QS_DEF(Array<int>, inv_mapping1);
    QS_DEF(Array<int>, inv_mapping2);

    inv_mapping1.clear_resize(graph.vertexEnd());
    inv_mapping2.clear_resize(graph.vertexEnd());

    inv_mapping1.fffill();
    inv_mapping2.fffill();

    for (int i = 0; i < mapping1.size(); i++)
    {
        inv_mapping1[mapping1[i]] = i;
        inv_mapping2[mapping2[i]] = i;
    }

    MoleculeInChIUtils::Mapping m1(mapping1, inv_mapping1);
    MoleculeInChIUtils::Mapping m2(mapping2, inv_mapping2);

    MoleculeInChICompoment& self = *(MoleculeInChICompoment*)context;

    int diff = self.main_layer_connections.compareMappings(m1, m2);
    if (diff != 0)
        return diff;

    diff = self.hydrogens_layer.compareMappings(m1, m2);
    if (diff != 0)
        return diff;

    diff = self.cistrans_stereochemistry_layer.compareMappings(m1, m2);
    if (diff != 0)
        return diff;

    diff = self.tetra_stereochemistry_layer.compareMappings(m1, m2);
    if (diff != 0)
        return diff;

    return 0;
}

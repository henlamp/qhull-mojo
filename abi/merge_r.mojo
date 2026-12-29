# Mojo port: henlamp.
# Copyright (c) 1993-2020 C.B. Barber.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull merge_r.c: the C symbols called from other qhull sources, bodies in qhull/qhull_merge.mojo."""
from qhull_errors import jump_failure
from qhull_merge import (all_merges, all_vertexmerges, appendmergeset, appendvertexmerge, basevertices, check_dupridge,
                         checkconnect, checkdelfacet, checkdelridge, checkzero, compare_anglemerge, compare_facetmerge,
                         comparevisit, copynonconvex, degen_redundant_facet, delridge_merge, drop_mergevertex,
                         find_newvertex, findbest_pinchedvertex, findbest_ridgevertex, findbest_test, findbestneighbor,
                         flippedmerges, forcedmerges, freemergesets, getmergeset, getmergeset_initial, getpinchedmerges,
                         hashridge, hashridge_find, hasmerge, initmergesets, makeridges, mark_dupridges,
                         maybe_duplicateridge, maybe_duplicateridges, maydropneighbor, merge_degenredundant,
                         merge_nonconvex, merge_pinchedvertices, merge_twisted, mergecycle, mergecycle_all,
                         mergecycle_facets, mergecycle_neighbors, mergecycle_ridges, mergecycle_vneighbors, mergefacet,
                         mergefacet2d, mergeneighbors, mergeridges, mergesimplex, mergevertex_del,
                         mergevertex_neighbors, mergevertices, neighbor_intersections, neighbor_vertices,
                         neighbor_vertices_facet, newvertices, next_vertexmerge, opposite_horizonfacet, postmerge,
                         premerge, reducevertices, redundant_vertex, remove_extravertices, remove_mergetype,
                         rename_adjacentvertex, rename_sharedvertex, renameridgevertex, renamevertex, test_appendmerge,
                         test_centrum_merge, test_degen_neighbors, test_nonsimplicial_merge, test_redundant_neighbors,
                         test_vneighbors, tracemerge, tracemerging, updatetested, vertexridges, vertexridges_facet,
                         willdelete)
from qhull_poly import bool_u32
from qhull import out_at, maybe_at
from raw import load


@export("qh_all_merges")
def qh_all_merges(qh: UInt64, othermerge_in: UInt32, vneighbors: UInt32) abi("C"):
    try:
        all_merges(qh, othermerge_in, vneighbors)
    except failure:
        jump_failure(failure)


@export("qh_all_vertexmerges")
def qh_all_vertexmerges(qh: UInt64, apexpointid: Int32, facet: UInt64, retryfacet: UInt64) abi("C"):
    try:
        all_vertexmerges(qh, apexpointid, facet, maybe_at[UInt64](retryfacet))
    except failure:
        jump_failure(failure)


@export("qh_appendmergeset")
def qh_appendmergeset(qh: UInt64, facet: UInt64, neighbor: UInt64, mergetype: Int32, dist: Float64,
                      angle: Float64) abi("C"):
    try:
        appendmergeset(qh, facet, neighbor, mergetype, dist, angle)
    except failure:
        jump_failure(failure)


@export("qh_appendvertexmerge")
def qh_appendvertexmerge(qh: UInt64, vertex: UInt64, destination: UInt64, mergetype: Int32, distance: Float64,
                         ridge1: UInt64, ridge2: UInt64) abi("C"):
    try:
        appendvertexmerge(qh, vertex, destination, mergetype, distance, ridge1, ridge2)
    except failure:
        jump_failure(failure)


@export("qh_basevertices")
def qh_basevertices(qh: UInt64, samecycle: UInt64) abi("C") -> UInt64:
    try:
        return basevertices(qh, samecycle)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_check_dupridge")
def qh_check_dupridge(qh: UInt64, facet1: UInt64, dist1: Float64, facet2: UInt64, dist2: Float64) abi("C"):
    try:
        check_dupridge(qh, facet1, dist1, facet2, dist2)
    except failure:
        jump_failure(failure)


@export("qh_checkconnect")
def qh_checkconnect(qh: UInt64) abi("C"):
    try:
        checkconnect(qh)
    except failure:
        jump_failure(failure)


@export("qh_checkdelfacet")
def qh_checkdelfacet(qh: UInt64, facet: UInt64, mergeset: UInt64) abi("C"):
    try:
        checkdelfacet(qh, facet, mergeset)
    except failure:
        jump_failure(failure)


@export("qh_checkdelridge")
def qh_checkdelridge(qh: UInt64) abi("C"):
    try:
        checkdelridge(qh)
    except failure:
        jump_failure(failure)


@export("qh_checkzero")
def qh_checkzero(qh: UInt64, testall: UInt32) abi("C") -> UInt32:
    try:
        return bool_u32(checkzero(qh, testall))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_compare_anglemerge")
def qh_compare_anglemerge(a: UInt64, b: UInt64) abi("C") -> Int32:
    return compare_anglemerge(load[UInt64](a), load[UInt64](b))


@export("qh_compare_facetmerge")
def qh_compare_facetmerge(a: UInt64, b: UInt64) abi("C") -> Int32:
    return compare_facetmerge(load[UInt64](a), load[UInt64](b))


@export("qh_comparevisit")
def qh_comparevisit(a: UInt64, b: UInt64) abi("C") -> Int32:
    return comparevisit(load[UInt64](a), load[UInt64](b))


@export("qh_copynonconvex")
def qh_copynonconvex(qh: UInt64, atridge: UInt64) abi("C"):
    try:
        copynonconvex(qh, atridge)
    except failure:
        jump_failure(failure)


@export("qh_degen_redundant_facet")
def qh_degen_redundant_facet(qh: UInt64, facet: UInt64) abi("C"):
    try:
        degen_redundant_facet(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_delridge_merge")
def qh_delridge_merge(qh: UInt64, ridge: UInt64) abi("C"):
    try:
        delridge_merge(qh, ridge)
    except failure:
        jump_failure(failure)


@export("qh_drop_mergevertex")
def qh_drop_mergevertex(qh: UInt64, merge: UInt64) abi("C"):
    try:
        drop_mergevertex(qh, merge)
    except failure:
        jump_failure(failure)


@export("qh_find_newvertex")
def qh_find_newvertex(qh: UInt64, oldvertex: UInt64, vertices: UInt64, ridges: UInt64) abi("C") -> UInt64:
    try:
        return find_newvertex(qh, oldvertex, vertices, ridges)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_findbest_pinchedvertex")
def qh_findbest_pinchedvertex(qh: UInt64, merge: UInt64, apex: UInt64, nearestp: UInt64,
                              distp: UInt64) abi("C") -> UInt64:
    try:
        return findbest_pinchedvertex(qh, merge, apex, out_at[UInt64](nearestp), out_at[Float64](distp))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_findbest_ridgevertex")
def qh_findbest_ridgevertex(qh: UInt64, ridge: UInt64, pinchedp: UInt64, distp: UInt64) abi("C") -> UInt64:
    try:
        return findbest_ridgevertex(qh, ridge, out_at[UInt64](pinchedp), out_at[Float64](distp))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_findbest_test")
def qh_findbest_test(qh: UInt64, testcentrum: UInt32, facet: UInt64, neighbor: UInt64, bestfacet: UInt64, distp: UInt64,
                     mindistp: UInt64, maxdistp: UInt64) abi("C"):
    try:
        findbest_test(qh, testcentrum != 0, facet, neighbor, out_at[UInt64](bestfacet), out_at[Float64](distp),
                      out_at[Float64](mindistp), out_at[Float64](maxdistp))
    except failure:
        jump_failure(failure)


@export("qh_findbestneighbor")
def qh_findbestneighbor(qh: UInt64, facet: UInt64, distp: UInt64, mindistp: UInt64,
                        maxdistp: UInt64) abi("C") -> UInt64:
    try:
        return findbestneighbor(qh, facet, out_at[Float64](distp), out_at[Float64](mindistp), out_at[Float64](maxdistp))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_flippedmerges")
def qh_flippedmerges(qh: UInt64, facetlist: UInt64, wasmerge: UInt64) abi("C"):
    try:
        flippedmerges(qh, facetlist, out_at[UInt32](wasmerge))
    except failure:
        jump_failure(failure)


@export("qh_forcedmerges")
def qh_forcedmerges(qh: UInt64, wasmerge: UInt64) abi("C"):
    try:
        forcedmerges(qh, out_at[UInt32](wasmerge))
    except failure:
        jump_failure(failure)


@export("qh_freemergesets")
def qh_freemergesets(qh: UInt64) abi("C"):
    try:
        freemergesets(qh)
    except failure:
        jump_failure(failure)


@export("qh_getmergeset")
def qh_getmergeset(qh: UInt64, facetlist: UInt64) abi("C"):
    try:
        getmergeset(qh, facetlist)
    except failure:
        jump_failure(failure)


@export("qh_getmergeset_initial")
def qh_getmergeset_initial(qh: UInt64, facetlist: UInt64) abi("C"):
    try:
        getmergeset_initial(qh, facetlist)
    except failure:
        jump_failure(failure)


@export("qh_getpinchedmerges")
def qh_getpinchedmerges(qh: UInt64, apex: UInt64, maxdupdist: Float64, iscoplanar: UInt64) abi("C") -> UInt32:
    try:
        return bool_u32(getpinchedmerges(qh, apex, maxdupdist, out_at[UInt32](iscoplanar)))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_hashridge")
def qh_hashridge(qh: UInt64, hashtable: UInt64, hashsize: Int32, ridge: UInt64, oldvertex: UInt64) abi("C"):
    try:
        hashridge(qh, hashtable, hashsize, ridge, oldvertex)
    except failure:
        jump_failure(failure)


@export("qh_hashridge_find")
def qh_hashridge_find(qh: UInt64, hashtable: UInt64, hashsize: Int32, ridge: UInt64, vertex: UInt64, oldvertex: UInt64,
                      hashslot: UInt64) abi("C") -> UInt64:
    try:
        return hashridge_find(qh, hashtable, hashsize, ridge, vertex, oldvertex, out_at[Int32](hashslot))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_hasmerge")
def qh_hasmerge(mergeset: UInt64, type: Int32, facetA: UInt64, facetB: UInt64) abi("C") -> UInt32:
    return bool_u32(hasmerge(mergeset, type, facetA, facetB))


@export("qh_initmergesets")
def qh_initmergesets(qh: UInt64) abi("C"):
    try:
        initmergesets(qh)
    except failure:
        jump_failure(failure)


@export("qh_makeridges")
def qh_makeridges(qh: UInt64, facet: UInt64) abi("C"):
    try:
        makeridges(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_mark_dupridges")
def qh_mark_dupridges(qh: UInt64, facetlist: UInt64, allmerges: UInt32) abi("C"):
    try:
        mark_dupridges(qh, facetlist, allmerges)
    except failure:
        jump_failure(failure)


@export("qh_maybe_duplicateridge")
def qh_maybe_duplicateridge(qh: UInt64, ridgeA: UInt64) abi("C"):
    try:
        maybe_duplicateridge(qh, ridgeA)
    except failure:
        jump_failure(failure)


@export("qh_maybe_duplicateridges")
def qh_maybe_duplicateridges(qh: UInt64, facet: UInt64) abi("C"):
    try:
        maybe_duplicateridges(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_maydropneighbor")
def qh_maydropneighbor(qh: UInt64, facet: UInt64) abi("C"):
    try:
        maydropneighbor(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_merge_degenredundant")
def qh_merge_degenredundant(qh: UInt64) abi("C") -> Int32:
    try:
        return merge_degenredundant(qh)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_merge_nonconvex")
def qh_merge_nonconvex(qh: UInt64, facet1_in: UInt64, facet2_in: UInt64, mergetype: Int32) abi("C"):
    try:
        merge_nonconvex(qh, facet1_in, facet2_in, mergetype)
    except failure:
        jump_failure(failure)


@export("qh_merge_pinchedvertices")
def qh_merge_pinchedvertices(qh: UInt64, apexpointid: Int32) abi("C"):
    try:
        merge_pinchedvertices(qh, apexpointid)
    except failure:
        jump_failure(failure)


@export("qh_merge_twisted")
def qh_merge_twisted(qh: UInt64, facet1: UInt64, facet2: UInt64) abi("C"):
    try:
        merge_twisted(qh, facet1, facet2)
    except failure:
        jump_failure(failure)


@export("qh_mergecycle")
def qh_mergecycle(qh: UInt64, samecycle: UInt64, newfacet: UInt64) abi("C"):
    try:
        mergecycle(qh, samecycle, newfacet)
    except failure:
        jump_failure(failure)


@export("qh_mergecycle_all")
def qh_mergecycle_all(qh: UInt64, facetlist: UInt64, wasmerge: UInt64) abi("C"):
    try:
        mergecycle_all(qh, facetlist, out_at[UInt32](wasmerge))
    except failure:
        jump_failure(failure)


@export("qh_mergecycle_facets")
def qh_mergecycle_facets(qh: UInt64, samecycle: UInt64, newfacet: UInt64) abi("C"):
    try:
        mergecycle_facets(qh, samecycle, newfacet)
    except failure:
        jump_failure(failure)


@export("qh_mergecycle_neighbors")
def qh_mergecycle_neighbors(qh: UInt64, samecycle: UInt64, newfacet: UInt64) abi("C"):
    try:
        mergecycle_neighbors(qh, samecycle, newfacet)
    except failure:
        jump_failure(failure)


@export("qh_mergecycle_ridges")
def qh_mergecycle_ridges(qh: UInt64, samecycle: UInt64, newfacet: UInt64) abi("C"):
    try:
        mergecycle_ridges(qh, samecycle, newfacet)
    except failure:
        jump_failure(failure)


@export("qh_mergecycle_vneighbors")
def qh_mergecycle_vneighbors(qh: UInt64, samecycle: UInt64, newfacet: UInt64) abi("C"):
    try:
        mergecycle_vneighbors(qh, samecycle, newfacet)
    except failure:
        jump_failure(failure)


@export("qh_mergefacet")
def qh_mergefacet(qh: UInt64, facet1: UInt64, facet2: UInt64, mergetype: Int32, mindist: UInt64, maxdist: UInt64,
                  mergeapex: UInt32) abi("C"):
    try:
        mergefacet(qh, facet1, facet2, mergetype, maybe_at[Float64](mindist), maybe_at[Float64](maxdist), mergeapex)
    except failure:
        jump_failure(failure)


@export("qh_mergefacet2d")
def qh_mergefacet2d(qh: UInt64, facet1: UInt64, facet2: UInt64) abi("C"):
    try:
        mergefacet2d(qh, facet1, facet2)
    except failure:
        jump_failure(failure)


@export("qh_mergeneighbors")
def qh_mergeneighbors(qh: UInt64, facet1: UInt64, facet2: UInt64) abi("C"):
    try:
        mergeneighbors(qh, facet1, facet2)
    except failure:
        jump_failure(failure)


@export("qh_mergeridges")
def qh_mergeridges(qh: UInt64, facet1: UInt64, facet2: UInt64) abi("C"):
    try:
        mergeridges(qh, facet1, facet2)
    except failure:
        jump_failure(failure)


@export("qh_mergesimplex")
def qh_mergesimplex(qh: UInt64, facet1: UInt64, facet2: UInt64, mergeapex: UInt32) abi("C"):
    try:
        mergesimplex(qh, facet1, facet2, mergeapex)
    except failure:
        jump_failure(failure)


@export("qh_mergevertex_del")
def qh_mergevertex_del(qh: UInt64, vertex: UInt64, facet1: UInt64, facet2: UInt64) abi("C"):
    try:
        mergevertex_del(qh, vertex, facet1, facet2)
    except failure:
        jump_failure(failure)


@export("qh_mergevertex_neighbors")
def qh_mergevertex_neighbors(qh: UInt64, facet1: UInt64, facet2: UInt64) abi("C"):
    try:
        mergevertex_neighbors(qh, facet1, facet2)
    except failure:
        jump_failure(failure)


@export("qh_mergevertices")
def qh_mergevertices(qh: UInt64, vertices1: UInt64, vertices2: UInt64) abi("C"):
    try:
        mergevertices(qh, vertices1, out_at[UInt64](vertices2))
    except failure:
        jump_failure(failure)


@export("qh_neighbor_intersections")
def qh_neighbor_intersections(qh: UInt64, vertex: UInt64) abi("C") -> UInt64:
    try:
        return neighbor_intersections(qh, vertex)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_neighbor_vertices")
def qh_neighbor_vertices(qh: UInt64, vertexA: UInt64, subridge: UInt64) abi("C") -> UInt64:
    try:
        return neighbor_vertices(qh, vertexA, subridge)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_neighbor_vertices_facet")
def qh_neighbor_vertices_facet(qh: UInt64, vertexA: UInt64, facet: UInt64, vertices: UInt64) abi("C"):
    try:
        neighbor_vertices_facet(qh, vertexA, facet, out_at[UInt64](vertices))
    except failure:
        jump_failure(failure)


@export("qh_newvertices")
def qh_newvertices(qh: UInt64, vertices: UInt64) abi("C"):
    try:
        newvertices(qh, vertices)
    except failure:
        jump_failure(failure)


@export("qh_next_vertexmerge")
def qh_next_vertexmerge(qh: UInt64) abi("C") -> UInt64:
    try:
        return next_vertexmerge(qh)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_opposite_horizonfacet")
def qh_opposite_horizonfacet(qh: UInt64, merge: UInt64, opposite: UInt64) abi("C") -> UInt64:
    try:
        return opposite_horizonfacet(qh, merge, out_at[UInt64](opposite))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_postmerge")
def qh_postmerge(qh: UInt64, reason: UInt64, maxcentrum: Float64, maxangle: Float64, vneighbors: UInt32) abi("C"):
    try:
        postmerge(qh, reason, maxcentrum, maxangle, vneighbors)
    except failure:
        jump_failure(failure)


@export("qh_premerge")
def qh_premerge(qh: UInt64, apexpointid: Int32, maxcentrum: Float64, maxangle: Float64) abi("C"):
    try:
        premerge(qh, apexpointid, maxcentrum, maxangle)
    except failure:
        jump_failure(failure)


@export("qh_reducevertices")
def qh_reducevertices(qh: UInt64) abi("C") -> UInt32:
    try:
        return bool_u32(reducevertices(qh))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_redundant_vertex")
def qh_redundant_vertex(qh: UInt64, vertex: UInt64) abi("C") -> UInt64:
    try:
        return redundant_vertex(qh, vertex)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_remove_extravertices")
def qh_remove_extravertices(qh: UInt64, facet: UInt64) abi("C") -> UInt32:
    try:
        return bool_u32(remove_extravertices(qh, facet))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_remove_mergetype")
def qh_remove_mergetype(qh: UInt64, mergeset: UInt64, type: Int32) abi("C"):
    try:
        remove_mergetype(qh, mergeset, type)
    except failure:
        jump_failure(failure)


@export("qh_rename_adjacentvertex")
def qh_rename_adjacentvertex(qh: UInt64, oldvertex: UInt64, newvertex: UInt64, dist: Float64) abi("C"):
    try:
        rename_adjacentvertex(qh, oldvertex, newvertex, dist)
    except failure:
        jump_failure(failure)


@export("qh_rename_sharedvertex")
def qh_rename_sharedvertex(qh: UInt64, vertex: UInt64, facet: UInt64) abi("C") -> UInt64:
    try:
        return rename_sharedvertex(qh, vertex, facet)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_renameridgevertex")
def qh_renameridgevertex(qh: UInt64, ridge: UInt64, oldvertex: UInt64, newvertex: UInt64) abi("C") -> UInt32:
    try:
        return bool_u32(renameridgevertex(qh, ridge, oldvertex, newvertex))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_renamevertex")
def qh_renamevertex(qh: UInt64, oldvertex: UInt64, newvertex: UInt64, ridges: UInt64, oldfacet: UInt64,
                    neighborA: UInt64) abi("C"):
    try:
        renamevertex(qh, oldvertex, newvertex, ridges, oldfacet, neighborA)
    except failure:
        jump_failure(failure)


@export("qh_test_appendmerge")
def qh_test_appendmerge(qh: UInt64, facet: UInt64, neighbor: UInt64, simplicial: UInt32) abi("C") -> UInt32:
    try:
        return bool_u32(test_appendmerge(qh, facet, neighbor, simplicial != 0))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_test_centrum_merge")
def qh_test_centrum_merge(qh: UInt64, facet: UInt64, neighbor: UInt64, angle_in: Float64,
                          okangle: UInt32) abi("C") -> UInt32:
    try:
        return bool_u32(test_centrum_merge(qh, facet, neighbor, angle_in, okangle != 0))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_test_degen_neighbors")
def qh_test_degen_neighbors(qh: UInt64, facet: UInt64) abi("C"):
    try:
        test_degen_neighbors(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_test_nonsimplicial_merge")
def qh_test_nonsimplicial_merge(qh: UInt64, facet: UInt64, neighbor: UInt64, angle_in: Float64,
                                okangle: UInt32) abi("C") -> UInt32:
    try:
        return bool_u32(test_nonsimplicial_merge(qh, facet, neighbor, angle_in, okangle != 0))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_test_redundant_neighbors")
def qh_test_redundant_neighbors(qh: UInt64, facet: UInt64) abi("C"):
    try:
        test_redundant_neighbors(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_test_vneighbors")
def qh_test_vneighbors(qh: UInt64) abi("C") -> UInt32:
    try:
        return bool_u32(test_vneighbors(qh))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_tracemerge")
def qh_tracemerge(qh: UInt64, facet1: UInt64, facet2: UInt64, mergetype: Int32) abi("C"):
    try:
        tracemerge(qh, facet1, facet2, mergetype)
    except failure:
        jump_failure(failure)


@export("qh_tracemerging")
def qh_tracemerging(qh: UInt64) abi("C"):
    try:
        tracemerging(qh)
    except failure:
        jump_failure(failure)


@export("qh_updatetested")
def qh_updatetested(qh: UInt64, facet1: UInt64, facet2: UInt64) abi("C"):
    try:
        updatetested(qh, facet1, facet2)
    except failure:
        jump_failure(failure)


@export("qh_vertexridges")
def qh_vertexridges(qh: UInt64, vertex: UInt64, allneighbors: UInt32) abi("C") -> UInt64:
    try:
        return vertexridges(qh, vertex, allneighbors)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_vertexridges_facet")
def qh_vertexridges_facet(qh: UInt64, vertex: UInt64, facet: UInt64, ridges: UInt64) abi("C"):
    try:
        vertexridges_facet(qh, vertex, facet, out_at[UInt64](ridges))
    except failure:
        jump_failure(failure)


@export("qh_willdelete")
def qh_willdelete(qh: UInt64, facet: UInt64, replace: UInt64) abi("C"):
    try:
        willdelete(qh, facet, replace)
    except failure:
        jump_failure(failure)

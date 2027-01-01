# Mojo port: henlamp.
# Copyright (c) 1993-2020 C.B. Barber.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull merge_r.c: the C symbols called from other qhull sources, bodies in qhull/qhull_merge.mojo."""
from qhull_errors import jump_failure
from qhull_merge import (
    all_merges, all_vertexmerges, appendmergeset, appendvertexmerge, basevertices, check_dupridge, checkconnect,
    checkdelfacet, checkdelridge, checkzero, compare_anglemerge, compare_facetmerge, comparevisit,
    copynonconvex, degen_redundant_facet, delridge_merge, drop_mergevertex, find_newvertex,
    findbest_pinchedvertex, findbest_ridgevertex, findbest_test, findbestneighbor, flippedmerges, forcedmerges,
    freemergesets, getmergeset, getmergeset_initial, getpinchedmerges, hashridge, hashridge_find, hasmerge,
    initmergesets, makeridges, mark_dupridges, maybe_duplicateridge, maybe_duplicateridges, maydropneighbor,
    merge_degenredundant, merge_nonconvex, merge_pinchedvertices, merge_twisted, mergecycle, mergecycle_all,
    mergecycle_facets, mergecycle_neighbors, mergecycle_ridges, mergecycle_vneighbors, mergefacet, mergefacet2d,
    mergeneighbors, mergeridges, mergesimplex, mergevertex_del, mergevertex_neighbors, mergevertices,
    neighbor_intersections, neighbor_vertices, neighbor_vertices_facet, newvertices, next_vertexmerge,
    opposite_horizonfacet, postmerge, premerge, reducevertices, redundant_vertex, remove_extravertices,
    remove_mergetype, rename_adjacentvertex, rename_sharedvertex, renameridgevertex, renamevertex,
    test_appendmerge, test_centrum_merge, test_degen_neighbors, test_nonsimplicial_merge,
    test_redundant_neighbors, test_vneighbors, tracemerge, tracemerging, updatetested, vertexridges,
    vertexridges_facet, willdelete,
)
from qhull import maybe_at
from refs import CBool, Ref, Set
from structs import Facet, Merge, QhT, Ridge, Vertex


@export("qh_all_merges")
def qh_all_merges(qh: Ref[QhT], othermerge_in: UInt32, vneighbors: UInt32) abi("C"):
    try:
        all_merges(qh, othermerge_in != 0, vneighbors != 0)
    except failure:
        jump_failure(failure)


@export("qh_all_vertexmerges")
def qh_all_vertexmerges(qh: Ref[QhT], apexpointid: Int32, facet: Ref[Facet], retryfacet: Ref[Ref[Facet]]) abi("C"):
    try:
        all_vertexmerges(qh, apexpointid, facet, maybe_at(retryfacet))
    except failure:
        jump_failure(failure)


@export("qh_appendmergeset")
def qh_appendmergeset(
    qh: Ref[QhT], facet: Ref[Facet], neighbor: Ref[Facet], mergetype: Int32, dist: Float64, angle: Float64
) abi("C"):
    try:
        appendmergeset(qh, facet, neighbor, mergetype, dist, angle)
    except failure:
        jump_failure(failure)


@export("qh_appendvertexmerge")
def qh_appendvertexmerge(
    qh: Ref[QhT], vertex: Ref[Vertex], destination: Ref[Vertex], mergetype: Int32, distance: Float64,
    ridge1: Ref[Ridge], ridge2: Ref[Ridge]
) abi("C"):
    try:
        appendvertexmerge(qh, vertex, destination, mergetype, distance, ridge1, ridge2)
    except failure:
        jump_failure(failure)


@export("qh_basevertices")
def qh_basevertices(qh: Ref[QhT], samecycle: Ref[Facet]) abi("C") -> Set[Vertex]:
    try:
        return basevertices(qh, samecycle)
    except failure:
        jump_failure(failure)
    return None


@export("qh_check_dupridge")
def qh_check_dupridge(qh: Ref[QhT], facet1: Ref[Facet], dist1: Float64, facet2: Ref[Facet], dist2: Float64) abi("C"):
    try:
        check_dupridge(qh, facet1, dist1, facet2, dist2)
    except failure:
        jump_failure(failure)


@export("qh_checkconnect")
def qh_checkconnect(qh: Ref[QhT]) abi("C"):
    try:
        checkconnect(qh)
    except failure:
        jump_failure(failure)


@export("qh_checkdelfacet")
def qh_checkdelfacet(qh: Ref[QhT], facet: Ref[Facet], mergeset: Set[Merge]) abi("C"):
    try:
        checkdelfacet(qh, facet, mergeset)
    except failure:
        jump_failure(failure)


@export("qh_checkdelridge")
def qh_checkdelridge(qh: Ref[QhT]) abi("C"):
    try:
        checkdelridge(qh)
    except failure:
        jump_failure(failure)


@export("qh_checkzero")
def qh_checkzero(qh: Ref[QhT], testall: UInt32) abi("C") -> UInt32:
    try:
        return UInt32(checkzero(qh, testall != 0))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_compare_anglemerge")
def qh_compare_anglemerge(a: Ref[Ref[Merge]], b: Ref[Ref[Merge]]) abi("C") -> Int32:
    return compare_anglemerge(a[], b[])


@export("qh_compare_facetmerge")
def qh_compare_facetmerge(a: Ref[Ref[Merge]], b: Ref[Ref[Merge]]) abi("C") -> Int32:
    return compare_facetmerge(a[], b[])


@export("qh_comparevisit")
def qh_comparevisit(a: Ref[Ref[Vertex]], b: Ref[Ref[Vertex]]) abi("C") -> Int32:
    return comparevisit(a[], b[])


@export("qh_copynonconvex")
def qh_copynonconvex(qh: Ref[QhT], atridge: Ref[Ridge]) abi("C"):
    try:
        copynonconvex(qh, atridge)
    except failure:
        jump_failure(failure)


@export("qh_degen_redundant_facet")
def qh_degen_redundant_facet(qh: Ref[QhT], facet: Ref[Facet]) abi("C"):
    try:
        degen_redundant_facet(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_delridge_merge")
def qh_delridge_merge(qh: Ref[QhT], ridge: Ref[Ridge]) abi("C"):
    try:
        delridge_merge(qh, ridge)
    except failure:
        jump_failure(failure)


@export("qh_drop_mergevertex")
def qh_drop_mergevertex(qh: Ref[QhT], merge: Ref[Merge]) abi("C"):
    try:
        drop_mergevertex(qh, merge)
    except failure:
        jump_failure(failure)


@export("qh_find_newvertex")
def qh_find_newvertex(
    qh: Ref[QhT], oldvertex: Ref[Vertex], vertices: Set[Vertex], ridges: Set[Ridge]
) abi("C") -> Ref[Vertex]:
    try:
        return find_newvertex(qh, oldvertex, vertices, ridges)
    except failure:
        jump_failure(failure)
    return None


@export("qh_findbest_pinchedvertex")
def qh_findbest_pinchedvertex(
    qh: Ref[QhT], merge: Ref[Merge], apex: Ref[Vertex], nearestp: Ref[Ref[Vertex]], distp: Ref[Float64]
) abi("C") -> Ref[Vertex]:
    try:
        return findbest_pinchedvertex(qh, merge, apex, nearestp[], distp[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_findbest_ridgevertex")
def qh_findbest_ridgevertex(
    qh: Ref[QhT], ridge: Ref[Ridge], pinchedp: Ref[Ref[Vertex]], distp: Ref[Float64]
) abi("C") -> Ref[Vertex]:
    try:
        return findbest_ridgevertex(qh, ridge, pinchedp[], distp[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_findbest_test")
def qh_findbest_test(
    qh: Ref[QhT], testcentrum: UInt32, facet: Ref[Facet], neighbor: Ref[Facet], bestfacet: Ref[Ref[Facet]],
    distp: Ref[Float64], mindistp: Ref[Float64], maxdistp: Ref[Float64]
) abi("C"):
    try:
        findbest_test(qh, testcentrum != 0, facet, neighbor, bestfacet[], distp[], mindistp[], maxdistp[])
    except failure:
        jump_failure(failure)


@export("qh_findbestneighbor")
def qh_findbestneighbor(
    qh: Ref[QhT], facet: Ref[Facet], distp: Ref[Float64], mindistp: Ref[Float64], maxdistp: Ref[Float64]
) abi("C") -> Ref[Facet]:
    try:
        return findbestneighbor(qh, facet, distp[], mindistp[], maxdistp[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_flippedmerges")
def qh_flippedmerges(qh: Ref[QhT], facetlist: Ref[Facet], wasmerge: Ref[CBool]) abi("C"):
    try:
        flippedmerges(qh, facetlist, wasmerge[])
    except failure:
        jump_failure(failure)


@export("qh_forcedmerges")
def qh_forcedmerges(qh: Ref[QhT], wasmerge: Ref[CBool]) abi("C"):
    try:
        forcedmerges(qh, wasmerge[])
    except failure:
        jump_failure(failure)


@export("qh_freemergesets")
def qh_freemergesets(qh: Ref[QhT]) abi("C"):
    try:
        freemergesets(qh)
    except failure:
        jump_failure(failure)


@export("qh_getmergeset")
def qh_getmergeset(qh: Ref[QhT], facetlist: Ref[Facet]) abi("C"):
    try:
        getmergeset(qh, facetlist)
    except failure:
        jump_failure(failure)


@export("qh_getmergeset_initial")
def qh_getmergeset_initial(qh: Ref[QhT], facetlist: Ref[Facet]) abi("C"):
    try:
        getmergeset_initial(qh, facetlist)
    except failure:
        jump_failure(failure)


@export("qh_getpinchedmerges")
def qh_getpinchedmerges(
    qh: Ref[QhT], apex: Ref[Vertex], maxdupdist: Float64, iscoplanar: Ref[CBool]
) abi("C") -> UInt32:
    try:
        return UInt32(getpinchedmerges(qh, apex, maxdupdist, iscoplanar[]))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_hashridge")
def qh_hashridge(
    qh: Ref[QhT], hashtable: Set[Ridge], hashsize: Int32, ridge: Ref[Ridge], oldvertex: Ref[Vertex]
) abi("C"):
    try:
        hashridge(qh, hashtable, hashsize, ridge, oldvertex)
    except failure:
        jump_failure(failure)


@export("qh_hashridge_find")
def qh_hashridge_find(
    qh: Ref[QhT], hashtable: Set[Ridge], hashsize: Int32, ridge: Ref[Ridge], vertex: Ref[Vertex],
    oldvertex: Ref[Vertex], hashslot: Ref[Int32]
) abi("C") -> Ref[Ridge]:
    try:
        return hashridge_find(qh, hashtable, hashsize, ridge, vertex, oldvertex, hashslot[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_hasmerge")
def qh_hasmerge(mergeset: Set[Merge], type: Int32, facetA: Ref[Facet], facetB: Ref[Facet]) abi("C") -> UInt32:
    return UInt32(hasmerge(mergeset, type, facetA, facetB))


@export("qh_initmergesets")
def qh_initmergesets(qh: Ref[QhT]) abi("C"):
    try:
        initmergesets(qh)
    except failure:
        jump_failure(failure)


@export("qh_makeridges")
def qh_makeridges(qh: Ref[QhT], facet: Ref[Facet]) abi("C"):
    try:
        makeridges(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_mark_dupridges")
def qh_mark_dupridges(qh: Ref[QhT], facetlist: Ref[Facet], allmerges: UInt32) abi("C"):
    try:
        mark_dupridges(qh, facetlist, allmerges != 0)
    except failure:
        jump_failure(failure)


@export("qh_maybe_duplicateridge")
def qh_maybe_duplicateridge(qh: Ref[QhT], ridgeA: Ref[Ridge]) abi("C"):
    try:
        maybe_duplicateridge(qh, ridgeA)
    except failure:
        jump_failure(failure)


@export("qh_maybe_duplicateridges")
def qh_maybe_duplicateridges(qh: Ref[QhT], facet: Ref[Facet]) abi("C"):
    try:
        maybe_duplicateridges(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_maydropneighbor")
def qh_maydropneighbor(qh: Ref[QhT], facet: Ref[Facet]) abi("C"):
    try:
        maydropneighbor(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_merge_degenredundant")
def qh_merge_degenredundant(qh: Ref[QhT]) abi("C") -> Int32:
    try:
        return merge_degenredundant(qh)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_merge_nonconvex")
def qh_merge_nonconvex(qh: Ref[QhT], facet1_in: Ref[Facet], facet2_in: Ref[Facet], mergetype: Int32) abi("C"):
    try:
        merge_nonconvex(qh, facet1_in, facet2_in, mergetype)
    except failure:
        jump_failure(failure)


@export("qh_merge_pinchedvertices")
def qh_merge_pinchedvertices(qh: Ref[QhT], apexpointid: Int32) abi("C"):
    try:
        merge_pinchedvertices(qh, apexpointid)
    except failure:
        jump_failure(failure)


@export("qh_merge_twisted")
def qh_merge_twisted(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet]) abi("C"):
    try:
        merge_twisted(qh, facet1, facet2)
    except failure:
        jump_failure(failure)


@export("qh_mergecycle")
def qh_mergecycle(qh: Ref[QhT], samecycle: Ref[Facet], newfacet: Ref[Facet]) abi("C"):
    try:
        mergecycle(qh, samecycle, newfacet)
    except failure:
        jump_failure(failure)


@export("qh_mergecycle_all")
def qh_mergecycle_all(qh: Ref[QhT], facetlist: Ref[Facet], wasmerge: Ref[CBool]) abi("C"):
    try:
        mergecycle_all(qh, facetlist, wasmerge[])
    except failure:
        jump_failure(failure)


@export("qh_mergecycle_facets")
def qh_mergecycle_facets(qh: Ref[QhT], samecycle: Ref[Facet], newfacet: Ref[Facet]) abi("C"):
    try:
        mergecycle_facets(qh, samecycle, newfacet)
    except failure:
        jump_failure(failure)


@export("qh_mergecycle_neighbors")
def qh_mergecycle_neighbors(qh: Ref[QhT], samecycle: Ref[Facet], newfacet: Ref[Facet]) abi("C"):
    try:
        mergecycle_neighbors(qh, samecycle, newfacet)
    except failure:
        jump_failure(failure)


@export("qh_mergecycle_ridges")
def qh_mergecycle_ridges(qh: Ref[QhT], samecycle: Ref[Facet], newfacet: Ref[Facet]) abi("C"):
    try:
        mergecycle_ridges(qh, samecycle, newfacet)
    except failure:
        jump_failure(failure)


@export("qh_mergecycle_vneighbors")
def qh_mergecycle_vneighbors(qh: Ref[QhT], samecycle: Ref[Facet], newfacet: Ref[Facet]) abi("C"):
    try:
        mergecycle_vneighbors(qh, samecycle, newfacet)
    except failure:
        jump_failure(failure)


@export("qh_mergefacet")
def qh_mergefacet(
    qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet], mergetype: Int32, mindist: Ref[Float64],
    maxdist: Ref[Float64], mergeapex: UInt32
) abi("C"):
    try:
        mergefacet(qh, facet1, facet2, mergetype, maybe_at(mindist), maybe_at(maxdist), mergeapex != 0)
    except failure:
        jump_failure(failure)


@export("qh_mergefacet2d")
def qh_mergefacet2d(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet]) abi("C"):
    try:
        mergefacet2d(qh, facet1, facet2)
    except failure:
        jump_failure(failure)


@export("qh_mergeneighbors")
def qh_mergeneighbors(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet]) abi("C"):
    try:
        mergeneighbors(qh, facet1, facet2)
    except failure:
        jump_failure(failure)


@export("qh_mergeridges")
def qh_mergeridges(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet]) abi("C"):
    try:
        mergeridges(qh, facet1, facet2)
    except failure:
        jump_failure(failure)


@export("qh_mergesimplex")
def qh_mergesimplex(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet], mergeapex: UInt32) abi("C"):
    try:
        mergesimplex(qh, facet1, facet2, mergeapex != 0)
    except failure:
        jump_failure(failure)


@export("qh_mergevertex_del")
def qh_mergevertex_del(qh: Ref[QhT], vertex: Ref[Vertex], facet1: Ref[Facet], facet2: Ref[Facet]) abi("C"):
    try:
        mergevertex_del(qh, vertex, facet1, facet2)
    except failure:
        jump_failure(failure)


@export("qh_mergevertex_neighbors")
def qh_mergevertex_neighbors(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet]) abi("C"):
    try:
        mergevertex_neighbors(qh, facet1, facet2)
    except failure:
        jump_failure(failure)


@export("qh_mergevertices")
def qh_mergevertices(qh: Ref[QhT], vertices1: Set[Vertex], vertices2: Ref[Set[Vertex]]) abi("C"):
    try:
        mergevertices(qh, vertices1, vertices2[])
    except failure:
        jump_failure(failure)


@export("qh_neighbor_intersections")
def qh_neighbor_intersections(qh: Ref[QhT], vertex: Ref[Vertex]) abi("C") -> Set[Vertex]:
    try:
        return neighbor_intersections(qh, vertex)
    except failure:
        jump_failure(failure)
    return None


@export("qh_neighbor_vertices")
def qh_neighbor_vertices(qh: Ref[QhT], vertexA: Ref[Vertex], subridge: Set[Vertex]) abi("C") -> Set[Vertex]:
    try:
        return neighbor_vertices(qh, vertexA, subridge)
    except failure:
        jump_failure(failure)
    return None


@export("qh_neighbor_vertices_facet")
def qh_neighbor_vertices_facet(
    qh: Ref[QhT], vertexA: Ref[Vertex], facet: Ref[Facet], vertices: Ref[Set[Vertex]]
) abi("C"):
    try:
        neighbor_vertices_facet(qh, vertexA, facet, vertices[])
    except failure:
        jump_failure(failure)


@export("qh_newvertices")
def qh_newvertices(qh: Ref[QhT], vertices: Set[Vertex]) abi("C"):
    try:
        newvertices(qh, vertices)
    except failure:
        jump_failure(failure)


@export("qh_next_vertexmerge")
def qh_next_vertexmerge(qh: Ref[QhT]) abi("C") -> Ref[Merge]:
    try:
        return next_vertexmerge(qh)
    except failure:
        jump_failure(failure)
    return None


@export("qh_opposite_horizonfacet")
def qh_opposite_horizonfacet(qh: Ref[QhT], merge: Ref[Merge], opposite: Ref[Ref[Vertex]]) abi("C") -> Ref[Facet]:
    try:
        return opposite_horizonfacet(qh, merge, opposite[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_postmerge")
def qh_postmerge(
    qh: Ref[QhT], reason: Ref[UInt8], maxcentrum: Float64, maxangle: Float64, vneighbors: UInt32
) abi("C"):
    try:
        postmerge(qh, reason, maxcentrum, maxangle, vneighbors != 0)
    except failure:
        jump_failure(failure)


@export("qh_premerge")
def qh_premerge(qh: Ref[QhT], apexpointid: Int32, maxcentrum: Float64, maxangle: Float64) abi("C"):
    try:
        premerge(qh, apexpointid, maxcentrum, maxangle)
    except failure:
        jump_failure(failure)


@export("qh_reducevertices")
def qh_reducevertices(qh: Ref[QhT]) abi("C") -> UInt32:
    try:
        return UInt32(reducevertices(qh))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_redundant_vertex")
def qh_redundant_vertex(qh: Ref[QhT], vertex: Ref[Vertex]) abi("C") -> Ref[Vertex]:
    try:
        return redundant_vertex(qh, vertex)
    except failure:
        jump_failure(failure)
    return None


@export("qh_remove_extravertices")
def qh_remove_extravertices(qh: Ref[QhT], facet: Ref[Facet]) abi("C") -> UInt32:
    try:
        return UInt32(remove_extravertices(qh, facet))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_remove_mergetype")
def qh_remove_mergetype(qh: Ref[QhT], mergeset: Set[Merge], type: Int32) abi("C"):
    try:
        remove_mergetype(qh, mergeset, type)
    except failure:
        jump_failure(failure)


@export("qh_rename_adjacentvertex")
def qh_rename_adjacentvertex(qh: Ref[QhT], oldvertex: Ref[Vertex], newvertex: Ref[Vertex], dist: Float64) abi("C"):
    try:
        rename_adjacentvertex(qh, oldvertex, newvertex, dist)
    except failure:
        jump_failure(failure)


@export("qh_rename_sharedvertex")
def qh_rename_sharedvertex(qh: Ref[QhT], vertex: Ref[Vertex], facet: Ref[Facet]) abi("C") -> Ref[Vertex]:
    try:
        return rename_sharedvertex(qh, vertex, facet)
    except failure:
        jump_failure(failure)
    return None


@export("qh_renameridgevertex")
def qh_renameridgevertex(
    qh: Ref[QhT], ridge: Ref[Ridge], oldvertex: Ref[Vertex], newvertex: Ref[Vertex]
) abi("C") -> UInt32:
    try:
        return UInt32(renameridgevertex(qh, ridge, oldvertex, newvertex))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_renamevertex")
def qh_renamevertex(
    qh: Ref[QhT], oldvertex: Ref[Vertex], newvertex: Ref[Vertex], ridges: Set[Ridge], oldfacet: Ref[Facet],
    neighborA: Ref[Facet]
) abi("C"):
    try:
        renamevertex(qh, oldvertex, newvertex, ridges, oldfacet, neighborA)
    except failure:
        jump_failure(failure)


@export("qh_test_appendmerge")
def qh_test_appendmerge(qh: Ref[QhT], facet: Ref[Facet], neighbor: Ref[Facet], simplicial: UInt32) abi("C") -> UInt32:
    try:
        return UInt32(test_appendmerge(qh, facet, neighbor, simplicial != 0))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_test_centrum_merge")
def qh_test_centrum_merge(
    qh: Ref[QhT], facet: Ref[Facet], neighbor: Ref[Facet], angle_in: Float64, okangle: UInt32
) abi("C") -> UInt32:
    try:
        return UInt32(test_centrum_merge(qh, facet, neighbor, angle_in, okangle != 0))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_test_degen_neighbors")
def qh_test_degen_neighbors(qh: Ref[QhT], facet: Ref[Facet]) abi("C"):
    try:
        test_degen_neighbors(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_test_nonsimplicial_merge")
def qh_test_nonsimplicial_merge(
    qh: Ref[QhT], facet: Ref[Facet], neighbor: Ref[Facet], angle_in: Float64, okangle: UInt32
) abi("C") -> UInt32:
    try:
        return UInt32(test_nonsimplicial_merge(qh, facet, neighbor, angle_in, okangle != 0))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_test_redundant_neighbors")
def qh_test_redundant_neighbors(qh: Ref[QhT], facet: Ref[Facet]) abi("C"):
    try:
        test_redundant_neighbors(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_test_vneighbors")
def qh_test_vneighbors(qh: Ref[QhT]) abi("C") -> UInt32:
    try:
        return UInt32(test_vneighbors(qh))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_tracemerge")
def qh_tracemerge(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet], mergetype: Int32) abi("C"):
    try:
        tracemerge(qh, facet1, facet2, mergetype)
    except failure:
        jump_failure(failure)


@export("qh_tracemerging")
def qh_tracemerging(qh: Ref[QhT]) abi("C"):
    try:
        tracemerging(qh)
    except failure:
        jump_failure(failure)


@export("qh_updatetested")
def qh_updatetested(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet]) abi("C"):
    try:
        updatetested(qh, facet1, facet2)
    except failure:
        jump_failure(failure)


@export("qh_vertexridges")
def qh_vertexridges(qh: Ref[QhT], vertex: Ref[Vertex], allneighbors: UInt32) abi("C") -> Set[Ridge]:
    try:
        return vertexridges(qh, vertex, allneighbors != 0)
    except failure:
        jump_failure(failure)
    return None


@export("qh_vertexridges_facet")
def qh_vertexridges_facet(qh: Ref[QhT], vertex: Ref[Vertex], facet: Ref[Facet], ridges: Ref[Set[Ridge]]) abi("C"):
    try:
        vertexridges_facet(qh, vertex, facet, ridges[])
    except failure:
        jump_failure(failure)


@export("qh_willdelete")
def qh_willdelete(qh: Ref[QhT], facet: Ref[Facet], replace: Ref[Facet]) abi("C"):
    try:
        willdelete(qh, facet, replace)
    except failure:
        jump_failure(failure)

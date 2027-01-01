# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""C ABI exports for qhull_io, including Voronoi callback functions."""
from qhull_errors import jump_failure
from qhull_io import (
    VoronoiCallback, compare_facetarea, compare_facetvisit, compare_nummerge, copyfilename, countfacets,
    detvnorm, detvridge, detvridge3, dfacet, dvertex, eachvoronoi, eachvoronoi_all, facet2point, facetvertices,
    geomplanes, markkeep, markvoronoi, order_vertexneighbors, prepare_output, printafacet, printbegin,
    printcenter, printcentrum, printend, printend4geom, printextremes, printextremes_2d, printextremes_d,
    printfacet, printfacet2geom, printfacet2geom_points, printfacet2math, printfacet3geom_nonsimplicial,
    printfacet3geom_points, printfacet3geom_simplicial, printfacet3math, printfacet3vertex,
    printfacet4geom_nonsimplicial, printfacet4geom_simplicial, printfacetNvertex_nonsimplicial,
    printfacetNvertex_simplicial, printfacetheader, printfacetridges, printfacets, printhyperplaneintersection,
    printline3geom, printneighborhood, printpoint, printpoint3, printpointid, printpoints_out, printpointvect,
    printpointvect2, printridge, printspheres, printvdiagram, printvdiagram2, printvertex, printvertexlist,
    printvertices, printvneighbors, printvnorm, printvoronoi, printvridge, produce_output, produce_output2,
    projectdim3, readfeasible, readpoints, setfeasible, skipfacet, skipfilename,
)
from refs import CBool, Ref, Set
from structs import Facet, QhT, Ridge, Vertex


@export("qh_compare_facetarea")
def qh_compare_facetarea(a: Ref[Ref[Facet]], b: Ref[Ref[Facet]]) abi("C") -> Int32:
    return compare_facetarea(a[], b[])


@export("qh_compare_facetvisit")
def qh_compare_facetvisit(a: Ref[Ref[Facet]], b: Ref[Ref[Facet]]) abi("C") -> Int32:
    return compare_facetvisit(a[], b[])


@export("qh_compare_nummerge")
def qh_compare_nummerge(a: Ref[Ref[Facet]], b: Ref[Ref[Facet]]) abi("C") -> Int32:
    return compare_nummerge(a[], b[])


@export("qh_copyfilename")
def qh_copyfilename(qh: Ref[QhT], filename: Ref[UInt8], size: Int32, source: Ref[UInt8], length: Int32) abi("C"):
    try:
        copyfilename(qh, filename, size, source, length)
    except failure:
        jump_failure(failure)


@export("qh_countfacets")
def qh_countfacets(
    qh: Ref[QhT], facetlist: Ref[Facet], facets: Set[Facet], printall: UInt32, numfacetsp: Ref[Int32],
    numsimplicialp: Ref[Int32], totneighborsp: Ref[Int32], numridgesp: Ref[Int32], numcoplanarsp: Ref[Int32],
    numtricoplanarsp: Ref[Int32]
) abi("C"):
    try:
        countfacets(
            qh, facetlist, facets, printall != 0, numfacetsp[], numsimplicialp[], totneighborsp[], numridgesp[],
            numcoplanarsp[], numtricoplanarsp[]
        )
    except failure:
        jump_failure(failure)


@export("qh_detvnorm")
def qh_detvnorm(
    qh: Ref[QhT], vertex: Ref[Vertex], vertexA: Ref[Vertex], centers: Set[Facet], offsetp: Ref[Float64]
) abi("C") -> Ref[Float64]:
    try:
        return detvnorm(qh, vertex, vertexA, centers, offsetp[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_detvridge")
def qh_detvridge(qh: Ref[QhT], vertex: Ref[Vertex]) abi("C") -> Set[Facet]:
    try:
        return detvridge(qh, vertex)
    except failure:
        jump_failure(failure)
    return None


@export("qh_detvridge3")
def qh_detvridge3(qh: Ref[QhT], atvertex: Ref[Vertex], vertex: Ref[Vertex]) abi("C") -> Set[Facet]:
    try:
        return detvridge3(qh, atvertex, vertex)
    except failure:
        jump_failure(failure)
    return None


@export("qh_dfacet")
def qh_dfacet(qh: Ref[QhT], id: UInt32) abi("C"):
    try:
        dfacet(qh, id)
    except failure:
        jump_failure(failure)


@export("qh_dvertex")
def qh_dvertex(qh: Ref[QhT], id: UInt32) abi("C"):
    try:
        dvertex(qh, id)
    except failure:
        jump_failure(failure)


@export("qh_eachvoronoi")
def qh_eachvoronoi(
    qh: Ref[QhT], fp: Ref[NoneType], printvridge: UInt64, atvertex: Ref[Vertex], visitall: UInt32,
    innerouter: Int32, inorder: UInt32
) abi("C") -> Int32:
    try:
        return eachvoronoi(qh, fp, VoronoiCallback(0, printvridge), atvertex, visitall != 0, innerouter, inorder != 0)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_eachvoronoi_all")
def qh_eachvoronoi_all(
    qh: Ref[QhT], fp: Ref[NoneType], printvridge: UInt64, isUpper: UInt32, innerouter: Int32, inorder: UInt32
) abi("C") -> Int32:
    try:
        return eachvoronoi_all(qh, fp, VoronoiCallback(0, printvridge), isUpper != 0, innerouter, inorder != 0)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_facet2point")
def qh_facet2point(
    qh: Ref[QhT], facet: Ref[Facet], point0: Ref[Ref[Float64]], point1: Ref[Ref[Float64]], mindist: Ref[Float64]
) abi("C"):
    try:
        facet2point(qh, facet, point0[], point1[], mindist[])
    except failure:
        jump_failure(failure)


@export("qh_facetvertices")
def qh_facetvertices(
    qh: Ref[QhT], facetlist: Ref[Facet], facets: Set[Facet], allfacets: UInt32
) abi("C") -> Set[Vertex]:
    try:
        return facetvertices(qh, facetlist, facets, allfacets != 0)
    except failure:
        jump_failure(failure)
    return None


@export("qh_geomplanes")
def qh_geomplanes(qh: Ref[QhT], facet: Ref[Facet], outerplane: Ref[Float64], innerplane: Ref[Float64]) abi("C"):
    try:
        geomplanes(qh, facet, outerplane[], innerplane[])
    except failure:
        jump_failure(failure)


@export("qh_markkeep")
def qh_markkeep(qh: Ref[QhT], facetlist: Ref[Facet]) abi("C"):
    try:
        markkeep(qh, facetlist)
    except failure:
        jump_failure(failure)


@export("qh_markvoronoi")
def qh_markvoronoi(
    qh: Ref[QhT], facetlist: Ref[Facet], facets: Set[Facet], printall: UInt32, isLowerp: Ref[CBool],
    numcentersp: Ref[Int32]
) abi("C") -> Set[Vertex]:
    try:
        return markvoronoi(qh, facetlist, facets, printall != 0, isLowerp[], numcentersp[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_order_vertexneighbors")
def qh_order_vertexneighbors(qh: Ref[QhT], vertex: Ref[Vertex]) abi("C"):
    try:
        order_vertexneighbors(qh, vertex)
    except failure:
        jump_failure(failure)


@export("qh_prepare_output")
def qh_prepare_output(qh: Ref[QhT]) abi("C"):
    try:
        prepare_output(qh)
    except failure:
        jump_failure(failure)


@export("qh_printafacet")
def qh_printafacet(qh: Ref[QhT], fp: Ref[NoneType], format: Int32, facet: Ref[Facet], printall: UInt32) abi("C"):
    try:
        printafacet(qh, fp, format, facet, printall != 0)
    except failure:
        jump_failure(failure)


@export("qh_printbegin")
def qh_printbegin(
    qh: Ref[QhT], fp: Ref[NoneType], format: Int32, facetlist: Ref[Facet], facets: Set[Facet], printall: UInt32
) abi("C"):
    try:
        printbegin(qh, fp, format, facetlist, facets, printall != 0)
    except failure:
        jump_failure(failure)


@export("qh_printcenter")
def qh_printcenter(qh: Ref[QhT], fp: Ref[NoneType], format: Int32, string: Ref[UInt8], facet: Ref[Facet]) abi("C"):
    try:
        printcenter(qh, fp, format, string, facet)
    except failure:
        jump_failure(failure)


@export("qh_printcentrum")
def qh_printcentrum(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], radius: Float64) abi("C"):
    try:
        printcentrum(qh, fp, facet, radius)
    except failure:
        jump_failure(failure)


@export("qh_printend")
def qh_printend(
    qh: Ref[QhT], fp: Ref[NoneType], format: Int32, facetlist: Ref[Facet], facets: Set[Facet], printall: UInt32
) abi("C"):
    try:
        printend(qh, fp, format, facetlist, facets, printall != 0)
    except failure:
        jump_failure(failure)


@export("qh_printend4geom")
def qh_printend4geom(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], nump: Ref[Int32], printall: UInt32) abi("C"):
    try:
        printend4geom(qh, fp, facet, nump[], printall != 0)
    except failure:
        jump_failure(failure)


@export("qh_printextremes")
def qh_printextremes(
    qh: Ref[QhT], fp: Ref[NoneType], facetlist: Ref[Facet], facets: Set[Facet], printall: UInt32
) abi("C"):
    try:
        printextremes(qh, fp, facetlist, facets, printall != 0)
    except failure:
        jump_failure(failure)


@export("qh_printextremes_2d")
def qh_printextremes_2d(
    qh: Ref[QhT], fp: Ref[NoneType], facetlist: Ref[Facet], facets: Set[Facet], printall: UInt32
) abi("C"):
    try:
        printextremes_2d(qh, fp, facetlist, facets, printall != 0)
    except failure:
        jump_failure(failure)


@export("qh_printextremes_d")
def qh_printextremes_d(
    qh: Ref[QhT], fp: Ref[NoneType], facetlist: Ref[Facet], facets: Set[Facet], printall: UInt32
) abi("C"):
    try:
        printextremes_d(qh, fp, facetlist, facets, printall != 0)
    except failure:
        jump_failure(failure)


@export("qh_printfacet")
def qh_printfacet(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet]) abi("C"):
    try:
        printfacet(qh, fp, facet)
    except failure:
        jump_failure(failure)


@export("qh_printfacet2geom")
def qh_printfacet2geom(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], color: Ref[Float64]) abi("C"):
    try:
        printfacet2geom(qh, fp, facet, color)
    except failure:
        jump_failure(failure)


@export("qh_printfacet2geom_points")
def qh_printfacet2geom_points(
    qh: Ref[QhT], fp: Ref[NoneType], point1: Ref[Float64], point2: Ref[Float64], facet: Ref[Facet], offset: Float64,
    color: Ref[Float64]
) abi("C"):
    try:
        printfacet2geom_points(qh, fp, point1, point2, facet, offset, color)
    except failure:
        jump_failure(failure)


@export("qh_printfacet2math")
def qh_printfacet2math(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], format: Int32, notfirst: Int32) abi("C"):
    try:
        printfacet2math(qh, fp, facet, format, notfirst)
    except failure:
        jump_failure(failure)


@export("qh_printfacet3geom_nonsimplicial")
def qh_printfacet3geom_nonsimplicial(
    qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], color: Ref[Float64]
) abi("C"):
    try:
        printfacet3geom_nonsimplicial(qh, fp, facet, color)
    except failure:
        jump_failure(failure)


@export("qh_printfacet3geom_points")
def qh_printfacet3geom_points(
    qh: Ref[QhT], fp: Ref[NoneType], points: Set[Float64], facet: Ref[Facet], offset: Float64, color: Ref[Float64]
) abi("C"):
    try:
        printfacet3geom_points(qh, fp, points, facet, offset, color)
    except failure:
        jump_failure(failure)


@export("qh_printfacet3geom_simplicial")
def qh_printfacet3geom_simplicial(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], color: Ref[Float64]) abi("C"):
    try:
        printfacet3geom_simplicial(qh, fp, facet, color)
    except failure:
        jump_failure(failure)


@export("qh_printfacet3math")
def qh_printfacet3math(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], format: Int32, notfirst: Int32) abi("C"):
    try:
        printfacet3math(qh, fp, facet, format, notfirst)
    except failure:
        jump_failure(failure)


@export("qh_printfacet3vertex")
def qh_printfacet3vertex(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], format: Int32) abi("C"):
    try:
        printfacet3vertex(qh, fp, facet, format)
    except failure:
        jump_failure(failure)


@export("qh_printfacet4geom_nonsimplicial")
def qh_printfacet4geom_nonsimplicial(
    qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], color: Ref[Float64]
) abi("C"):
    try:
        printfacet4geom_nonsimplicial(qh, fp, facet, color)
    except failure:
        jump_failure(failure)


@export("qh_printfacet4geom_simplicial")
def qh_printfacet4geom_simplicial(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], color: Ref[Float64]) abi("C"):
    try:
        printfacet4geom_simplicial(qh, fp, facet, color)
    except failure:
        jump_failure(failure)


@export("qh_printfacetNvertex_nonsimplicial")
def qh_printfacetNvertex_nonsimplicial(
    qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], id: Int32, format: Int32
) abi("C"):
    try:
        printfacetNvertex_nonsimplicial(qh, fp, facet, id, format)
    except failure:
        jump_failure(failure)


@export("qh_printfacetNvertex_simplicial")
def qh_printfacetNvertex_simplicial(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], format: Int32) abi("C"):
    try:
        printfacetNvertex_simplicial(qh, fp, facet, format)
    except failure:
        jump_failure(failure)


@export("qh_printfacetheader")
def qh_printfacetheader(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet]) abi("C"):
    try:
        printfacetheader(qh, fp, facet)
    except failure:
        jump_failure(failure)


@export("qh_printfacetridges")
def qh_printfacetridges(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet]) abi("C"):
    try:
        printfacetridges(qh, fp, facet)
    except failure:
        jump_failure(failure)


@export("qh_printfacets")
def qh_printfacets(
    qh: Ref[QhT], fp: Ref[NoneType], format: Int32, facetlist: Ref[Facet], facets: Set[Facet], printall: UInt32
) abi("C"):
    try:
        printfacets(qh, fp, format, facetlist, facets, printall != 0)
    except failure:
        jump_failure(failure)


@export("qh_printhyperplaneintersection")
def qh_printhyperplaneintersection(
    qh: Ref[QhT], fp: Ref[NoneType], facet1: Ref[Facet], facet2: Ref[Facet], vertices: Set[Vertex],
    color: Ref[Float64]
) abi("C"):
    try:
        printhyperplaneintersection(qh, fp, facet1, facet2, vertices, color)
    except failure:
        jump_failure(failure)


@export("qh_printline3geom")
def qh_printline3geom(
    qh: Ref[QhT], fp: Ref[NoneType], pointA: Ref[Float64], pointB: Ref[Float64], color: Ref[Float64]
) abi("C"):
    try:
        printline3geom(qh, fp, pointA, pointB, color)
    except failure:
        jump_failure(failure)


@export("qh_printneighborhood")
def qh_printneighborhood(
    qh: Ref[QhT], fp: Ref[NoneType], format: Int32, facetA: Ref[Facet], facetB_in: Ref[Facet], printall: UInt32
) abi("C"):
    try:
        printneighborhood(qh, fp, format, facetA, facetB_in, printall != 0)
    except failure:
        jump_failure(failure)


@export("qh_printpoint")
def qh_printpoint(qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8], point: Ref[Float64]) abi("C"):
    try:
        printpoint(qh, fp, string, point)
    except failure:
        jump_failure(failure)


@export("qh_printpoint3")
def qh_printpoint3(qh: Ref[QhT], fp: Ref[NoneType], point: Ref[Float64]) abi("C"):
    try:
        printpoint3(qh, fp, point)
    except failure:
        jump_failure(failure)


@export("qh_printpointid")
def qh_printpointid(
    qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8], dim: Int32, point: Ref[Float64], id: Int32
) abi("C"):
    try:
        printpointid(qh, fp, string, dim, point, id)
    except failure:
        jump_failure(failure)


@export("qh_printpoints_out")
def qh_printpoints_out(
    qh: Ref[QhT], fp: Ref[NoneType], facetlist: Ref[Facet], facets: Set[Facet], printall: UInt32
) abi("C"):
    try:
        printpoints_out(qh, fp, facetlist, facets, printall != 0)
    except failure:
        jump_failure(failure)


@export("qh_printpointvect")
def qh_printpointvect(
    qh: Ref[QhT], fp: Ref[NoneType], point: Ref[Float64], normal: Ref[Float64], center: Ref[Float64],
    radius: Float64, color: Ref[Float64]
) abi("C"):
    try:
        printpointvect(qh, fp, point, normal, center, radius, color)
    except failure:
        jump_failure(failure)


@export("qh_printpointvect2")
def qh_printpointvect2(
    qh: Ref[QhT], fp: Ref[NoneType], point: Ref[Float64], normal: Ref[Float64], center: Ref[Float64],
    radius: Float64
) abi("C"):
    try:
        printpointvect2(qh, fp, point, normal, center, radius)
    except failure:
        jump_failure(failure)


@export("qh_printridge")
def qh_printridge(qh: Ref[QhT], fp: Ref[NoneType], ridge: Ref[Ridge]) abi("C"):
    try:
        printridge(qh, fp, ridge)
    except failure:
        jump_failure(failure)


@export("qh_printspheres")
def qh_printspheres(qh: Ref[QhT], fp: Ref[NoneType], vertices: Set[Vertex], radius: Float64) abi("C"):
    try:
        printspheres(qh, fp, vertices, radius)
    except failure:
        jump_failure(failure)


@export("qh_printvdiagram")
def qh_printvdiagram(
    qh: Ref[QhT], fp: Ref[NoneType], format: Int32, facetlist: Ref[Facet], facets: Set[Facet], printall: UInt32
) abi("C"):
    try:
        printvdiagram(qh, fp, format, facetlist, facets, printall != 0)
    except failure:
        jump_failure(failure)


@export("qh_printvdiagram2")
def qh_printvdiagram2(
    qh: Ref[QhT], fp: Ref[NoneType], printvridge: UInt64, vertices: Set[Vertex], innerouter: Int32, inorder: UInt32
) abi("C") -> Int32:
    try:
        return printvdiagram2(qh, fp, VoronoiCallback(0, printvridge), vertices, innerouter, inorder != 0)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_printvertex")
def qh_printvertex(qh: Ref[QhT], fp: Ref[NoneType], vertex: Ref[Vertex]) abi("C"):
    try:
        printvertex(qh, fp, vertex)
    except failure:
        jump_failure(failure)


@export("qh_printvertexlist")
def qh_printvertexlist(
    qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8], facetlist: Ref[Facet], facets: Set[Facet],
    printall: UInt32
) abi("C"):
    try:
        printvertexlist(qh, fp, string, facetlist, facets, printall != 0)
    except failure:
        jump_failure(failure)


@export("qh_printvertices")
def qh_printvertices(qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8], vertices: Set[Vertex]) abi("C"):
    try:
        printvertices(qh, fp, string, vertices)
    except failure:
        jump_failure(failure)


@export("qh_printvneighbors")
def qh_printvneighbors(
    qh: Ref[QhT], fp: Ref[NoneType], facetlist: Ref[Facet], facets: Set[Facet], printall: UInt32
) abi("C"):
    try:
        printvneighbors(qh, fp, facetlist, facets, printall != 0)
    except failure:
        jump_failure(failure)


@export("qh_printvnorm")
def qh_printvnorm(
    qh: Ref[QhT], fp: Ref[NoneType], vertex: Ref[Vertex], vertexA: Ref[Vertex], centers: Set[Facet],
    unbounded: UInt32
) abi("C"):
    try:
        printvnorm(qh, fp, vertex, vertexA, centers, unbounded != 0)
    except failure:
        jump_failure(failure)


@export("qh_printvoronoi")
def qh_printvoronoi(
    qh: Ref[QhT], fp: Ref[NoneType], format: Int32, facetlist: Ref[Facet], facets: Set[Facet], printall: UInt32
) abi("C"):
    try:
        printvoronoi(qh, fp, format, facetlist, facets, printall != 0)
    except failure:
        jump_failure(failure)


@export("qh_printvridge")
def qh_printvridge(
    qh: Ref[QhT], fp: Ref[NoneType], vertex: Ref[Vertex], vertexA: Ref[Vertex], centers: Set[Facet],
    unbounded: UInt32
) abi("C"):
    try:
        printvridge(qh, fp, vertex, vertexA, centers, unbounded != 0)
    except failure:
        jump_failure(failure)


@export("qh_produce_output")
def qh_produce_output(qh: Ref[QhT]) abi("C"):
    try:
        produce_output(qh)
    except failure:
        jump_failure(failure)


@export("qh_produce_output2")
def qh_produce_output2(qh: Ref[QhT]) abi("C"):
    try:
        produce_output2(qh)
    except failure:
        jump_failure(failure)


@export("qh_projectdim3")
def qh_projectdim3(qh: Ref[QhT], source: Ref[Float64], destination: Ref[Float64]) abi("C"):
    projectdim3(qh, source, destination)


@export("qh_readfeasible")
def qh_readfeasible(qh: Ref[QhT], dim: Int32, curline: Ref[UInt8]) abi("C") -> Int32:
    try:
        return readfeasible(qh, dim, curline)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_readpoints")
def qh_readpoints(
    qh: Ref[QhT], numpoints: Ref[Int32], dimension: Ref[Int32], ismalloc: Ref[CBool]
) abi("C") -> Ref[Float64]:
    try:
        return readpoints(qh, numpoints[], dimension[], ismalloc[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_setfeasible")
def qh_setfeasible(qh: Ref[QhT], dim: Int32) abi("C"):
    try:
        setfeasible(qh, dim)
    except failure:
        jump_failure(failure)


@export("qh_skipfacet")
def qh_skipfacet(qh: Ref[QhT], facet: Ref[Facet]) abi("C") -> UInt32:
    return UInt32(skipfacet(qh, facet))


@export("qh_skipfilename")
def qh_skipfilename(qh: Ref[QhT], filename: Ref[UInt8]) abi("C") -> Ref[UInt8]:
    try:
        return skipfilename(qh, filename)
    except failure:
        jump_failure(failure)
    return None

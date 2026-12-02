# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""C ABI exports for qhull_io, including Voronoi callback functions."""
from qhull_errors import jump_failure
from qhull_io import (VoronoiCallback, compare_facetarea, compare_facetvisit, compare_nummerge, copyfilename, countfacets, detvnorm,
                      detvridge, detvridge3, dfacet, dvertex, eachvoronoi, eachvoronoi_all, facet2point, facetvertices,
                      geomplanes, markkeep, markvoronoi, order_vertexneighbors, prepare_output, printafacet, printbegin,
                      printcenter, printcentrum, printend, printend4geom, printextremes, printextremes_2d,
                      printextremes_d, printfacet, printfacet2geom, printfacet2geom_points, printfacet2math,
                      printfacet3geom_nonsimplicial, printfacet3geom_points, printfacet3geom_simplicial,
                      printfacet3math, printfacet3vertex, printfacet4geom_nonsimplicial, printfacet4geom_simplicial,
                      printfacetNvertex_nonsimplicial, printfacetNvertex_simplicial, printfacetheader, printfacetridges,
                      printfacets, printhyperplaneintersection, printline3geom, printneighborhood, printpoint,
                      printpoint3, printpointid, printpoints_out, printpointvect, printpointvect2, printridge,
                      printspheres, printvdiagram, printvdiagram2, printvertex, printvertexlist, printvertices,
                      printvneighbors, printvnorm, printvoronoi, printvridge, produce_output, produce_output2,
                      projectdim3, readfeasible, readpoints, setfeasible, skipfacet, skipfilename)
from qhull_poly import bool_u32
from qhull import out_at
from raw import load


@export("qh_compare_facetarea")
def qh_compare_facetarea(a: UInt64, b: UInt64) abi("C") -> Int32:
    return compare_facetarea(load[UInt64](a), load[UInt64](b))


@export("qh_compare_facetvisit")
def qh_compare_facetvisit(a: UInt64, b: UInt64) abi("C") -> Int32:
    return compare_facetvisit(load[UInt64](a), load[UInt64](b))


@export("qh_compare_nummerge")
def qh_compare_nummerge(a: UInt64, b: UInt64) abi("C") -> Int32:
    return compare_nummerge(load[UInt64](a), load[UInt64](b))


@export("qh_copyfilename")
def qh_copyfilename(qh: UInt64, filename: UInt64, size: Int32, source: UInt64, length: Int32) abi("C"):
    try:
        copyfilename(qh, filename, size, source, length)
    except failure:
        jump_failure(failure)


@export("qh_countfacets")
def qh_countfacets(qh: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32, numfacetsp: UInt64,
                   numsimplicialp: UInt64, totneighborsp: UInt64, numridgesp: UInt64, numcoplanarsp: UInt64,
                   numtricoplanarsp: UInt64) abi("C"):
    try:
        countfacets(qh, facetlist, facets, printall, out_at[Int32](numfacetsp), out_at[Int32](numsimplicialp), out_at[Int32](totneighborsp), out_at[Int32](numridgesp), out_at[Int32](numcoplanarsp), out_at[Int32](numtricoplanarsp))
    except failure:
        jump_failure(failure)


@export("qh_detvnorm")
def qh_detvnorm(qh: UInt64, vertex: UInt64, vertexA: UInt64, centers: UInt64, offsetp: UInt64) abi("C") -> UInt64:
    try:
        return detvnorm(qh, vertex, vertexA, centers, out_at[Float64](offsetp))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_detvridge")
def qh_detvridge(qh: UInt64, vertex: UInt64) abi("C") -> UInt64:
    try:
        return detvridge(qh, vertex)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_detvridge3")
def qh_detvridge3(qh: UInt64, atvertex: UInt64, vertex: UInt64) abi("C") -> UInt64:
    try:
        return detvridge3(qh, atvertex, vertex)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_dfacet")
def qh_dfacet(qh: UInt64, id: UInt32) abi("C"):
    try:
        dfacet(qh, id)
    except failure:
        jump_failure(failure)


@export("qh_dvertex")
def qh_dvertex(qh: UInt64, id: UInt32) abi("C"):
    try:
        dvertex(qh, id)
    except failure:
        jump_failure(failure)


@export("qh_eachvoronoi")
def qh_eachvoronoi(qh: UInt64, fp: UInt64, printvridge: UInt64, atvertex: UInt64, visitall: UInt32,
                   innerouter: Int32, inorder: UInt32) abi("C") -> Int32:
    try:
        return eachvoronoi(qh, fp, VoronoiCallback(0, printvridge), atvertex, visitall, innerouter, inorder)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_eachvoronoi_all")
def qh_eachvoronoi_all(qh: UInt64, fp: UInt64, printvridge: UInt64, isUpper: UInt32, innerouter: Int32,
                       inorder: UInt32) abi("C") -> Int32:
    try:
        return eachvoronoi_all(qh, fp, VoronoiCallback(0, printvridge), isUpper, innerouter, inorder)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_facet2point")
def qh_facet2point(qh: UInt64, facet: UInt64, point0: UInt64, point1: UInt64, mindist: UInt64) abi("C"):
    try:
        facet2point(qh, facet, out_at[UInt64](point0), out_at[UInt64](point1), out_at[Float64](mindist))
    except failure:
        jump_failure(failure)


@export("qh_facetvertices")
def qh_facetvertices(qh: UInt64, facetlist: UInt64, facets: UInt64, allfacets: UInt32) abi("C") -> UInt64:
    try:
        return facetvertices(qh, facetlist, facets, allfacets)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_geomplanes")
def qh_geomplanes(qh: UInt64, facet: UInt64, outerplane: UInt64, innerplane: UInt64) abi("C"):
    try:
        geomplanes(qh, facet, out_at[Float64](outerplane), out_at[Float64](innerplane))
    except failure:
        jump_failure(failure)


@export("qh_markkeep")
def qh_markkeep(qh: UInt64, facetlist: UInt64) abi("C"):
    try:
        markkeep(qh, facetlist)
    except failure:
        jump_failure(failure)


@export("qh_markvoronoi")
def qh_markvoronoi(qh: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32, isLowerp: UInt64,
                   numcentersp: UInt64) abi("C") -> UInt64:
    try:
        return markvoronoi(qh, facetlist, facets, printall, out_at[UInt32](isLowerp), out_at[Int32](numcentersp))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_order_vertexneighbors")
def qh_order_vertexneighbors(qh: UInt64, vertex: UInt64) abi("C"):
    try:
        order_vertexneighbors(qh, vertex)
    except failure:
        jump_failure(failure)


@export("qh_prepare_output")
def qh_prepare_output(qh: UInt64) abi("C"):
    try:
        prepare_output(qh)
    except failure:
        jump_failure(failure)


@export("qh_printafacet")
def qh_printafacet(qh: UInt64, fp: UInt64, format: Int32, facet: UInt64, printall: UInt32) abi("C"):
    try:
        printafacet(qh, fp, format, facet, printall)
    except failure:
        jump_failure(failure)


@export("qh_printbegin")
def qh_printbegin(qh: UInt64, fp: UInt64, format: Int32, facetlist: UInt64, facets: UInt64, printall: UInt32) abi("C"):
    try:
        printbegin(qh, fp, format, facetlist, facets, printall)
    except failure:
        jump_failure(failure)


@export("qh_printcenter")
def qh_printcenter(qh: UInt64, fp: UInt64, format: Int32, string: UInt64, facet: UInt64) abi("C"):
    try:
        printcenter(qh, fp, format, string, facet)
    except failure:
        jump_failure(failure)


@export("qh_printcentrum")
def qh_printcentrum(qh: UInt64, fp: UInt64, facet: UInt64, radius: Float64) abi("C"):
    try:
        printcentrum(qh, fp, facet, radius)
    except failure:
        jump_failure(failure)


@export("qh_printend")
def qh_printend(qh: UInt64, fp: UInt64, format: Int32, facetlist: UInt64, facets: UInt64, printall: UInt32) abi("C"):
    try:
        printend(qh, fp, format, facetlist, facets, printall)
    except failure:
        jump_failure(failure)


@export("qh_printend4geom")
def qh_printend4geom(qh: UInt64, fp: UInt64, facet: UInt64, nump: UInt64, printall: UInt32) abi("C"):
    try:
        printend4geom(qh, fp, facet, out_at[Int32](nump), printall)
    except failure:
        jump_failure(failure)


@export("qh_printextremes")
def qh_printextremes(qh: UInt64, fp: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32) abi("C"):
    try:
        printextremes(qh, fp, facetlist, facets, printall)
    except failure:
        jump_failure(failure)


@export("qh_printextremes_2d")
def qh_printextremes_2d(qh: UInt64, fp: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32) abi("C"):
    try:
        printextremes_2d(qh, fp, facetlist, facets, printall)
    except failure:
        jump_failure(failure)


@export("qh_printextremes_d")
def qh_printextremes_d(qh: UInt64, fp: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32) abi("C"):
    try:
        printextremes_d(qh, fp, facetlist, facets, printall)
    except failure:
        jump_failure(failure)


@export("qh_printfacet")
def qh_printfacet(qh: UInt64, fp: UInt64, facet: UInt64) abi("C"):
    try:
        printfacet(qh, fp, facet)
    except failure:
        jump_failure(failure)


@export("qh_printfacet2geom")
def qh_printfacet2geom(qh: UInt64, fp: UInt64, facet: UInt64, color: UInt64) abi("C"):
    try:
        printfacet2geom(qh, fp, facet, color)
    except failure:
        jump_failure(failure)


@export("qh_printfacet2geom_points")
def qh_printfacet2geom_points(qh: UInt64, fp: UInt64, point1: UInt64, point2: UInt64, facet: UInt64,
                              offset: Float64, color: UInt64) abi("C"):
    try:
        printfacet2geom_points(qh, fp, point1, point2, facet, offset, color)
    except failure:
        jump_failure(failure)


@export("qh_printfacet2math")
def qh_printfacet2math(qh: UInt64, fp: UInt64, facet: UInt64, format: Int32, notfirst: Int32) abi("C"):
    try:
        printfacet2math(qh, fp, facet, format, notfirst)
    except failure:
        jump_failure(failure)


@export("qh_printfacet3geom_nonsimplicial")
def qh_printfacet3geom_nonsimplicial(qh: UInt64, fp: UInt64, facet: UInt64, color: UInt64) abi("C"):
    try:
        printfacet3geom_nonsimplicial(qh, fp, facet, color)
    except failure:
        jump_failure(failure)


@export("qh_printfacet3geom_points")
def qh_printfacet3geom_points(qh: UInt64, fp: UInt64, points: UInt64, facet: UInt64, offset: Float64, color: UInt64) abi("C"):
    try:
        printfacet3geom_points(qh, fp, points, facet, offset, color)
    except failure:
        jump_failure(failure)


@export("qh_printfacet3geom_simplicial")
def qh_printfacet3geom_simplicial(qh: UInt64, fp: UInt64, facet: UInt64, color: UInt64) abi("C"):
    try:
        printfacet3geom_simplicial(qh, fp, facet, color)
    except failure:
        jump_failure(failure)


@export("qh_printfacet3math")
def qh_printfacet3math(qh: UInt64, fp: UInt64, facet: UInt64, format: Int32, notfirst: Int32) abi("C"):
    try:
        printfacet3math(qh, fp, facet, format, notfirst)
    except failure:
        jump_failure(failure)


@export("qh_printfacet3vertex")
def qh_printfacet3vertex(qh: UInt64, fp: UInt64, facet: UInt64, format: Int32) abi("C"):
    try:
        printfacet3vertex(qh, fp, facet, format)
    except failure:
        jump_failure(failure)


@export("qh_printfacet4geom_nonsimplicial")
def qh_printfacet4geom_nonsimplicial(qh: UInt64, fp: UInt64, facet: UInt64, color: UInt64) abi("C"):
    try:
        printfacet4geom_nonsimplicial(qh, fp, facet, color)
    except failure:
        jump_failure(failure)


@export("qh_printfacet4geom_simplicial")
def qh_printfacet4geom_simplicial(qh: UInt64, fp: UInt64, facet: UInt64, color: UInt64) abi("C"):
    try:
        printfacet4geom_simplicial(qh, fp, facet, color)
    except failure:
        jump_failure(failure)


@export("qh_printfacetNvertex_nonsimplicial")
def qh_printfacetNvertex_nonsimplicial(qh: UInt64, fp: UInt64, facet: UInt64, id: Int32, format: Int32) abi("C"):
    try:
        printfacetNvertex_nonsimplicial(qh, fp, facet, id, format)
    except failure:
        jump_failure(failure)


@export("qh_printfacetNvertex_simplicial")
def qh_printfacetNvertex_simplicial(qh: UInt64, fp: UInt64, facet: UInt64, format: Int32) abi("C"):
    try:
        printfacetNvertex_simplicial(qh, fp, facet, format)
    except failure:
        jump_failure(failure)


@export("qh_printfacetheader")
def qh_printfacetheader(qh: UInt64, fp: UInt64, facet: UInt64) abi("C"):
    try:
        printfacetheader(qh, fp, facet)
    except failure:
        jump_failure(failure)


@export("qh_printfacetridges")
def qh_printfacetridges(qh: UInt64, fp: UInt64, facet: UInt64) abi("C"):
    try:
        printfacetridges(qh, fp, facet)
    except failure:
        jump_failure(failure)


@export("qh_printfacets")
def qh_printfacets(qh: UInt64, fp: UInt64, format: Int32, facetlist: UInt64, facets: UInt64, printall: UInt32) abi("C"):
    try:
        printfacets(qh, fp, format, facetlist, facets, printall)
    except failure:
        jump_failure(failure)


@export("qh_printhyperplaneintersection")
def qh_printhyperplaneintersection(qh: UInt64, fp: UInt64, facet1: UInt64, facet2: UInt64, vertices: UInt64,
                                   color: UInt64) abi("C"):
    try:
        printhyperplaneintersection(qh, fp, facet1, facet2, vertices, color)
    except failure:
        jump_failure(failure)


@export("qh_printline3geom")
def qh_printline3geom(qh: UInt64, fp: UInt64, pointA: UInt64, pointB: UInt64, color: UInt64) abi("C"):
    try:
        printline3geom(qh, fp, pointA, pointB, color)
    except failure:
        jump_failure(failure)


@export("qh_printneighborhood")
def qh_printneighborhood(qh: UInt64, fp: UInt64, format: Int32, facetA: UInt64, facetB_in: UInt64, printall: UInt32) abi("C"):
    try:
        printneighborhood(qh, fp, format, facetA, facetB_in, printall)
    except failure:
        jump_failure(failure)


@export("qh_printpoint")
def qh_printpoint(qh: UInt64, fp: UInt64, string: UInt64, point: UInt64) abi("C"):
    try:
        printpoint(qh, fp, string, point)
    except failure:
        jump_failure(failure)


@export("qh_printpoint3")
def qh_printpoint3(qh: UInt64, fp: UInt64, point: UInt64) abi("C"):
    try:
        printpoint3(qh, fp, point)
    except failure:
        jump_failure(failure)


@export("qh_printpointid")
def qh_printpointid(qh: UInt64, fp: UInt64, string: UInt64, dim: Int32, point: UInt64, id: Int32) abi("C"):
    try:
        printpointid(qh, fp, string, dim, point, id)
    except failure:
        jump_failure(failure)


@export("qh_printpoints_out")
def qh_printpoints_out(qh: UInt64, fp: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32) abi("C"):
    try:
        printpoints_out(qh, fp, facetlist, facets, printall)
    except failure:
        jump_failure(failure)


@export("qh_printpointvect")
def qh_printpointvect(qh: UInt64, fp: UInt64, point: UInt64, normal: UInt64, center: UInt64, radius: Float64,
                      color: UInt64) abi("C"):
    try:
        printpointvect(qh, fp, point, normal, center, radius, color)
    except failure:
        jump_failure(failure)


@export("qh_printpointvect2")
def qh_printpointvect2(qh: UInt64, fp: UInt64, point: UInt64, normal: UInt64, center: UInt64, radius: Float64) abi("C"):
    try:
        printpointvect2(qh, fp, point, normal, center, radius)
    except failure:
        jump_failure(failure)


@export("qh_printridge")
def qh_printridge(qh: UInt64, fp: UInt64, ridge: UInt64) abi("C"):
    try:
        printridge(qh, fp, ridge)
    except failure:
        jump_failure(failure)


@export("qh_printspheres")
def qh_printspheres(qh: UInt64, fp: UInt64, vertices: UInt64, radius: Float64) abi("C"):
    try:
        printspheres(qh, fp, vertices, radius)
    except failure:
        jump_failure(failure)


@export("qh_printvdiagram")
def qh_printvdiagram(qh: UInt64, fp: UInt64, format: Int32, facetlist: UInt64, facets: UInt64, printall: UInt32) abi("C"):
    try:
        printvdiagram(qh, fp, format, facetlist, facets, printall)
    except failure:
        jump_failure(failure)


@export("qh_printvdiagram2")
def qh_printvdiagram2(qh: UInt64, fp: UInt64, printvridge: UInt64, vertices: UInt64, innerouter: Int32,
                      inorder: UInt32) abi("C") -> Int32:
    try:
        return printvdiagram2(qh, fp, VoronoiCallback(0, printvridge), vertices, innerouter, inorder)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_printvertex")
def qh_printvertex(qh: UInt64, fp: UInt64, vertex: UInt64) abi("C"):
    try:
        printvertex(qh, fp, vertex)
    except failure:
        jump_failure(failure)


@export("qh_printvertexlist")
def qh_printvertexlist(qh: UInt64, fp: UInt64, string: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32) abi("C"):
    try:
        printvertexlist(qh, fp, string, facetlist, facets, printall)
    except failure:
        jump_failure(failure)


@export("qh_printvertices")
def qh_printvertices(qh: UInt64, fp: UInt64, string: UInt64, vertices: UInt64) abi("C"):
    try:
        printvertices(qh, fp, string, vertices)
    except failure:
        jump_failure(failure)


@export("qh_printvneighbors")
def qh_printvneighbors(qh: UInt64, fp: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32) abi("C"):
    try:
        printvneighbors(qh, fp, facetlist, facets, printall)
    except failure:
        jump_failure(failure)


@export("qh_printvnorm")
def qh_printvnorm(qh: UInt64, fp: UInt64, vertex: UInt64, vertexA: UInt64, centers: UInt64, unbounded: UInt32) abi("C"):
    try:
        printvnorm(qh, fp, vertex, vertexA, centers, unbounded)
    except failure:
        jump_failure(failure)


@export("qh_printvoronoi")
def qh_printvoronoi(qh: UInt64, fp: UInt64, format: Int32, facetlist: UInt64, facets: UInt64, printall: UInt32) abi("C"):
    try:
        printvoronoi(qh, fp, format, facetlist, facets, printall)
    except failure:
        jump_failure(failure)


@export("qh_printvridge")
def qh_printvridge(qh: UInt64, fp: UInt64, vertex: UInt64, vertexA: UInt64, centers: UInt64, unbounded: UInt32) abi("C"):
    try:
        printvridge(qh, fp, vertex, vertexA, centers, unbounded)
    except failure:
        jump_failure(failure)


@export("qh_produce_output")
def qh_produce_output(qh: UInt64) abi("C"):
    try:
        produce_output(qh)
    except failure:
        jump_failure(failure)


@export("qh_produce_output2")
def qh_produce_output2(qh: UInt64) abi("C"):
    try:
        produce_output2(qh)
    except failure:
        jump_failure(failure)


@export("qh_projectdim3")
def qh_projectdim3(qh: UInt64, source: UInt64, destination: UInt64) abi("C"):
    projectdim3(qh, source, destination)


@export("qh_readfeasible")
def qh_readfeasible(qh: UInt64, dim: Int32, curline: UInt64) abi("C") -> Int32:
    try:
        return readfeasible(qh, dim, curline)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_readpoints")
def qh_readpoints(qh: UInt64, numpoints: UInt64, dimension: UInt64, ismalloc: UInt64) abi("C") -> UInt64:
    try:
        return readpoints(qh, out_at[Int32](numpoints), out_at[Int32](dimension), out_at[UInt32](ismalloc))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_setfeasible")
def qh_setfeasible(qh: UInt64, dim: Int32) abi("C"):
    try:
        setfeasible(qh, dim)
    except failure:
        jump_failure(failure)


@export("qh_skipfacet")
def qh_skipfacet(qh: UInt64, facet: UInt64) abi("C") -> UInt32:
    return bool_u32(skipfacet(qh, facet))


@export("qh_skipfilename")
def qh_skipfilename(qh: UInt64, filename: UInt64) abi("C") -> UInt64:
    try:
        return skipfilename(qh, filename)
    except failure:
        jump_failure(failure)
    return 0

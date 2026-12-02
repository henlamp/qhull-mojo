# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Polyhedron checks, initial simplex, ridge handling and triangulation (poly2_r.c)."""
from cstdio import cptr, cformat, VERSION
from qhull_errors import QhullFailure
from std.collections import Array
from std.ffi import external_call
from std.math import floor, sqrt
from raw import load, store
from qhull import cstr, errexit, f64, fprintf, i32, ptr, set_f64, set_i32, set_ptr, set_u32, u32, \
    flag, set_flag, out_ptr, out_at, out_addr, RealOut, IntOut, BoolOut, SetOut, QHMEM_FERR
from qhull_layout import *
from qhull_libqhull import addpoint, errexit2, joggle_restart, partitionall, partitioncoplanar
from qhull_geom2 import detroundoff, detsimplex, facetcenter, findgooddist, inthresholds, maxmin, maxouter, \
    maxsimplex, orientoutside, outerinner, scalelast, vertex_bestdist
from qhull_global import PRINTnone, PRINTsummary, option
from qhull_geom import checkflipped, distplane_value, fabs_, facet_id, ferr, findbest, findbesthorizon, findbestnew, \
    findfacet_all, first_, getdistance, fmax_, furthest_id, getangle, getcenter, getcentrum, getid_, is_true, \
    point_id, pointid, setfacetplane, vertexneighbors, ZERO_DELAUNAY
from qhull_mem import mem_alloc, mem_free
from qhull_merge import MRGmirror, appendmergeset, checkdelridge, freemergesets, hasmerge, initmergesets, \
    willdelete
from qhull_poly import ALL, AS_VORONOI, UINT_MAX, appendfacet, appendvertex, bool_u32, delfacet, gethash, \
    makenew_nonsimplicial, makenew_simplicial, matchnewfacets, matchvertices, newfacet, otherfacet_, \
    removefacet, set_index_, tracing, update_vertexneighbors, vertex_id, vgetid_, zero_bytes
from qhull_random import RANDOM_MAX, random_int
from qhull_set import elem, elem_addr, return_size, set_addnth, set_append, set_check, set_compact, set_del, \
    set_dellast, set_delnthsorted, set_equal, set_equal_skip, set_free, set_in, set_index, set_new, \
    set_new_delnthsorted, set_print, set_replace, set_size, set_temp, set_tempfree, set_temppush, \
    set_truncate, set_zero
from qhull_stat import newstats, set_wval, set_zval, wmax_, wmin_, zadd_, zinc_, zmax_
from qhull_user import errprint, printfacetlist, printhelp_narrowhull
from qhull_io import printfacet, printpoint, printvertexlist

comptime ORIENT_CLOCK = False  # qh_ORIENTclock
comptime AS_CENTRUM: Int32 = 2  # qh_AScentrum
comptime qh_INITIALsearch: Int32 = 6
comptime qh_MAXnarrow: Float64 = -0.99999999
comptime qh_WARNnarrow: Float64 = -0.999999999999999
comptime qh_PRINTgeom: Int32 = 7
comptime qh_RESETvisible: UInt32 = 1
comptime ALGORITHMfault: Int32 = 0  # qh_ALGORITHMfault
comptime DATAfault: Int32 = 1  # qh_DATAfault
comptime IScheckmax = True  # qh_IScheckmax
comptime NOupper = True  # qh_NOupper
comptime MAXcheckpoint: Int32 = 10  # qh_MAXcheckpoint
comptime VERIFYdirect: Float64 = 1000000  # qh_VERIFYdirect
comptime WIDE_DUPRIDGE: Float64 = 50  # qh_WIDEdupridge
comptime HASH_FACTOR: Int32 = 2  # qh_HASHfactor
comptime WIDEmaxoutside: Float64 = 100  # qh_WIDEmaxoutside
comptime WIDEmaxoutside2: Float64 = 10 * WIDEmaxoutside  # qh_WIDEmaxoutside2

# --- macros and functions of other qhull sources ---

@inline(.always)
def fmin_(a: Float64, b: Float64) -> Float64:
    return b if a > b else a

@inline(.always)
def ridge_id(ridge: UInt64) -> Int64:
    return Int64(Int32(u32(ridge, RIDGE_id)))

# --- poly2_r.c ---

def addfacetvertex(qh: UInt64, facet: UInt64, newvertex: UInt64) raises QhullFailure -> UInt32:
    """qh_addfacetvertex: adds newvertex to facet's vertices (sorted by decreasing id) unless there."""
    var vertex_i: Int32 = 0
    var isnew = True
    var vertices = ptr(facet, FACET_vertices)
    if vertices:
        var vertex_n = set_size(qh, vertices)
        while vertex_i < vertex_n:
            var vertex = elem(vertices, vertex_i)
            if u32(vertex, VERTEX_id) < u32(newvertex, VERTEX_id):
                break
            elif u32(vertex, VERTEX_id) == u32(newvertex, VERTEX_id):
                isnew = False
                break
            vertex_i += 1
    if isnew:
        set_addnth(qh, out_at[UInt64](facet + UInt64(FACET_vertices)), vertex_i, newvertex)
    return bool_u32(isnew)

def addhash(newelem: UInt64, hashtable: UInt64, hashsize: Int32, hash: Int32):
    """qh_addhash: adds newelem to the open-addressed hashtable at hash unless there."""
    var scan = hash
    var e = elem(hashtable, scan)
    while e:
        if e == newelem:
            break
        scan += 1
        if scan >= hashsize:
            scan = 0
        e = elem(hashtable, scan)
    if not e:
        store[UInt64](elem_addr(hashtable, scan), newelem)

def check_bestdist(qh: UInt64) raises QhullFailure:
    """qh_check_bestdist: checks that all points are below maxouter of their best facet."""
    var waserror = False
    var unassigned: Bool
    var errfacet1 = UInt64(0)
    var errfacet2 = UInt64(0)
    var facetlist = Array[UInt64, 1](fill=0)
    var dist = Array[Float64, 1](fill=0)
    var maxdist = -REALmax
    var numpart = Array[Int32, 1](fill=0)
    var notgood: Int32 = 0
    var notverified: Int32 = 0
    if tracing(qh, 1):
        fprintf(qh, 1020, cptr(ferr(qh)), cformat("qh_check_bestdist: check points below nearest facet.  Facet_list f%d\n"), Int32(facet_id(ptr(qh, QH_facet_list))))
    var maxoutside = maxouter(qh)
    maxoutside += f64(qh, QH_DISTround)
    if tracing(qh, 1):
        fprintf(qh, 1021, cptr(ferr(qh)), cformat("qh_check_bestdist: check that all points are within %2.2g of best facet\n"), Float64(maxoutside))
    var facets = Array[UInt64, 1](fill=pointfacet(qh))
    if is_true(qh, QH_PRINTprecision):
        fprintf(qh, 8091, cptr(ferr(qh)), cformat("\nqhull output completed.  Verifying that %d points are\nbelow %2.2g of the nearest %sfacet.\n"), Int32(set_size(qh, facets[0])), Float64(maxoutside), cptr(cstr("good ") if is_true(qh, QH_ONLYgood) else cstr("")))
    var facet_n = set_size(qh, facets[0])
    for facet_i in range(Int(facet_n)):
        var facet = elem(facets[0], Int32(facet_i))
        if facet:
            unassigned = False
        else:
            unassigned = True
            facet = ptr(qh, QH_facet_list)
        var point = point_(qh, Int32(facet_i))
        if point == ptr(qh, QH_GOODpointp):
            continue
        dist[0] = distplane_value(qh, point, facet)
        numpart[0] += 1
        var bestfacet = findbesthorizon(qh, bool_u32(not IScheckmax), point, facet, bool_u32(NOupper), out_ptr(dist),
                                        out_ptr(numpart))
        if maxdist < dist[0]:
            maxdist = dist[0]
        if dist[0] > maxoutside:
            var isnotgood = False
            if is_true(qh, QH_ONLYgood) and not flag(bestfacet, FACET_good_BIT):
                bestfacet = findgooddist(qh, point, bestfacet, out_ptr(dist), out_ptr(facetlist))
                isnotgood = not (bestfacet != 0 and dist[0] > maxoutside)
            if isnotgood:
                notgood += 1
            else:
                waserror = True
                fprintf(qh, 6109, cptr(ferr(qh)), cformat("qhull precision error (qh_check_bestdist): point p%d is outside facet f%d, distance= %6.8g maxoutside= %6.8g\n"), Int32(facet_i), Int32(facet_id(bestfacet)), Float64(dist[0]), Float64(maxoutside))
                if errfacet1 != bestfacet:
                    errfacet2 = errfacet1
                    errfacet1 = bestfacet
        elif unassigned and dist[0] < -f64(qh, QH_MAXcoplanar):
            notverified += 1
    set_tempfree(qh, out_ptr(facets))
    if notverified != 0 and not is_true(qh, QH_DELAUNAY) and is_true(qh, QH_PRINTprecision):
        fprintf(qh, 8092, cptr(ferr(qh)), cformat("\n%d points were well inside the hull.  If the hull contains\na lens-shaped component, these points were not verified.  Use\noptions 'Qci Tv' to verify all points.\n"), Int32(notverified))
    if maxdist > f64(qh, QH_outside_err):
        fprintf(qh, 6110, cptr(ferr(qh)), cformat("qhull precision error (qh_check_bestdist): a coplanar point is %6.2g from convex hull.  The maximum value is qh.outside_err (%6.2g)\n"), Float64(maxdist), Float64(f64(qh, QH_outside_err)))
        errexit2(qh, qh_ERRprec, errfacet1, errfacet2)
    elif waserror and f64(qh, QH_outside_err) > REALmax / 2:
        errexit2(qh, qh_ERRprec, errfacet1, errfacet2)
    if i32(qh, QH_IStracing) != 0:
        fprintf(qh, 20, cptr(ferr(qh)), cformat("qh_check_bestdist: max distance outside %2.2g\n"), Float64(maxdist))

def check_maxout(qh: UInt64) raises QhullFailure:
    """qh_check_maxout: updates qh.min_vertex and qh.max_outside from the actual vertex and point distances."""
    var facetlist = Array[UInt64, 1](fill=0)
    var maxbestfacet = UInt64(0)
    var dist = Array[Float64, 1](fill=0)
    var nearest: Float64
    var maxpoint = UInt64(0)
    var numpart = Array[Int32, 1](fill=0)
    var notgood: Int32 = 0
    if tracing(qh, 1):
        fprintf(qh, 1022, cptr(ferr(qh)), cformat("qh_check_maxout: check and update qh.min_vertex %2.2g and qh.max_outside %2.2g\n"), Float64(f64(qh, QH_min_vertex)), Float64(f64(qh, QH_max_outside)))
    var minvertex_base = fmin_(f64(qh, QH_min_vertex), -(f64(qh, QH_ONEmerge) + f64(qh, QH_DISTround)))
    var maxoutside: Float64 = 0.0
    var mindist: Float64 = 0.0
    var minvertex = ptr(qh, QH_vertex_list)
    var maxfacet = ptr(qh, QH_facet_list)
    var minfacet = maxfacet
    var maxpointfacet = maxfacet
    var print0 = i32(qh, QH_PRINTout)
    if is_true(qh, QH_VERTEXneighbors) and (
            is_true(qh, QH_PRINTsummary) or is_true(qh, QH_KEEPinside) or is_true(qh, QH_KEEPcoplanar)
            or i32(qh, QH_TRACElevel) != 0 or is_true(qh, QH_PRINTstatistics) or is_true(qh, QH_VERIFYoutput)
            or is_true(qh, QH_CHECKfrequently) or print0 == PRINTsummary or print0 == PRINTnone):
        if tracing(qh, 1):
            fprintf(qh, 1023, cptr(ferr(qh)), cformat("qh_check_maxout: determine actual minvertex\n"))
        var vertices = Array[UInt64, 1](fill=pointvertex(qh))
        var vertex = ptr(qh, QH_vertex_list)
        while vertex and ptr(vertex, VERTEX_next):
            var np = first_(ptr(vertex, VERTEX_neighbors))
            while np and load[UInt64](np):
                var neighbor = load[UInt64](np)
                np += 8
                zinc_(qh, Zdistvertex)
                dist[0] = distplane_value(qh, ptr(vertex, VERTEX_point), neighbor)
                if dist[0] < mindist:
                    if (f64(qh, QH_min_vertex) / minvertex_base > WIDEmaxoutside
                            and (is_true(qh, QH_PRINTprecision) or not is_true(qh, QH_ALLOWwide))):
                        nearest = vertex_bestdist(qh, ptr(neighbor, FACET_vertices))
                        fprintf(qh, 7083, cptr(ferr(qh)), cformat("Qhull precision warning: in post-processing (qh_check_maxout) p%d(v%d) is %2.2g below f%d nearest vertices %2.2g\n"), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(vertex_id(vertex)), Float64(dist[0]), Int32(facet_id(neighbor)), Float64(nearest))
                    mindist = dist[0]
                    minvertex = vertex
                    minfacet = neighbor
                if (-dist[0] > f64(qh, QH_TRACEdist) or dist[0] > f64(qh, QH_TRACEdist)
                        or neighbor == ptr(qh, QH_tracefacet) or vertex == ptr(qh, QH_tracevertex)):
                    nearest = vertex_bestdist(qh, ptr(neighbor, FACET_vertices))
                    fprintf(qh, 8093, cptr(ferr(qh)), cformat("qh_check_maxout: p%d(v%d) is %.2g from f%d nearest vertices %2.2g\n"), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(vertex_id(vertex)), Float64(dist[0]), Int32(facet_id(neighbor)), Float64(nearest))
            vertex = ptr(vertex, VERTEX_next)
        if is_true(qh, QH_MERGING):
            wmin_(qh, Wminvertex, f64(qh, QH_min_vertex))
        set_f64(qh, QH_min_vertex, mindist)
        set_tempfree(qh, out_ptr(vertices))
    if tracing(qh, 1):
        fprintf(qh, 1055, cptr(ferr(qh)), cformat("qh_check_maxout: determine actual maxoutside\n"))
    var maxoutside_base = fmax_(f64(qh, QH_max_outside), f64(qh, QH_ONEmerge) + f64(qh, QH_DISTround))
    var facets = Array[UInt64, 1](fill=pointfacet(qh))
    var facet_n = set_size(qh, facets[0])
    for facet_i in range(Int(facet_n)):
        var facet = elem(facets[0], Int32(facet_i))
        if facet:
            var point = point_(qh, Int32(facet_i))
            if point == ptr(qh, QH_GOODpointp):
                continue
            zinc_(qh, Ztotcheck)
            dist[0] = distplane_value(qh, point, facet)
            numpart[0] += 1
            var bestfacet = findbesthorizon(qh, bool_u32(IScheckmax), point, facet, bool_u32(not NOupper),
                                            out_ptr(dist), out_ptr(numpart))
            if bestfacet and dist[0] >= maxoutside:
                var isnotgood = False
                if is_true(qh, QH_ONLYgood) and not flag(bestfacet, FACET_good_BIT):
                    bestfacet = findgooddist(qh, point, bestfacet, out_ptr(dist), out_ptr(facetlist))
                    isnotgood = not (bestfacet != 0 and dist[0] > maxoutside)
                if isnotgood:
                    notgood += 1
                elif (dist[0] / maxoutside_base > WIDEmaxoutside
                        and (is_true(qh, QH_PRINTprecision) or not is_true(qh, QH_ALLOWwide))):
                    nearest = vertex_bestdist(qh, ptr(bestfacet, FACET_vertices))
                    if nearest < fmax_(f64(qh, QH_ONEmerge), f64(qh, QH_max_outside)) * qh_RATIOcoplanaroutside * 2:
                        fprintf(qh, 7087, cptr(ferr(qh)), cformat("Qhull precision warning: in post-processing (qh_check_maxout) p%d for f%d is %2.2g above twisted facet f%d nearest vertices %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Float64(dist[0]), Int32(facet_id(bestfacet)), Float64(nearest))
                    else:
                        fprintf(qh, 7088, cptr(ferr(qh)), cformat("Qhull precision warning: in post-processing (qh_check_maxout) p%d for f%d is %2.2g above hidden facet f%d nearest vertices %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Float64(dist[0]), Int32(facet_id(bestfacet)), Float64(nearest))
                    maxbestfacet = bestfacet
                maxoutside = dist[0]
                maxfacet = bestfacet
                maxpoint = point
                maxpointfacet = facet
            if dist[0] > f64(qh, QH_TRACEdist) or (bestfacet != 0 and bestfacet == ptr(qh, QH_tracefacet)):
                fprintf(qh, 8094, cptr(ferr(qh)), cformat("qh_check_maxout: p%d is %.2g above f%d\n"), Int32(pointid(qh, point)), Float64(dist[0]), Int32(facet_id(bestfacet) if bestfacet else Int64(UINT_MAX)))
    zadd_(qh, Zcheckpart, numpart[0])
    set_tempfree(qh, out_ptr(facets))
    set_wval(qh, Wmaxout, maxoutside - f64(qh, QH_max_outside))
    wmax_(qh, Wmaxoutside, f64(qh, QH_max_outside))
    if not is_true(qh, QH_APPROXhull) and maxoutside > f64(qh, QH_DISTround):
        var facet = ptr(qh, QH_facet_list)
        while facet and ptr(facet, FACET_next):
            if maxoutside < f64(facet, FACET_maxoutside):
                if not is_true(qh, QH_KEEPcoplanar):
                    maxoutside = f64(facet, FACET_maxoutside)
                elif maxoutside + f64(qh, QH_DISTround) < f64(facet, FACET_maxoutside):
                    fprintf(qh, 7082, cptr(ferr(qh)), cformat("Qhull precision warning (qh_check_maxout): f%d.maxoutside (%4.4g) is greater than computed qh.max_outside (%2.2g) + qh.DISTround (%2.2g).  It should be less than or equal\n"), Int32(facet_id(facet)), Float64(f64(facet, FACET_maxoutside)), Float64(maxoutside), Float64(f64(qh, QH_DISTround)))
            facet = ptr(facet, FACET_next)
    set_f64(qh, QH_max_outside, maxoutside)
    nearcoplanar(qh)
    set_u32(qh, QH_maxoutdone, 1)
    if tracing(qh, 1):
        fprintf(qh, 1024, cptr(ferr(qh)), cformat("qh_check_maxout:  p%d(v%d) is qh.min_vertex %2.2g below facet f%d.  Point p%d for f%d is qh.max_outside %2.2g above f%d.  %d points are outside of not-good facets\n"), Int32(pointid(qh, ptr(minvertex, VERTEX_point))), Int32(vertex_id(minvertex)), Float64(f64(qh, QH_min_vertex)), Int32(facet_id(minfacet)), Int32(pointid(qh, maxpoint)), Int32(facet_id(maxpointfacet)), Float64(f64(qh, QH_max_outside)), Int32(facet_id(maxfacet)), Int32(notgood))
    if not is_true(qh, QH_ALLOWwide):
        var onemerge = f64(qh, QH_ONEmerge)
        if maxoutside / maxoutside_base > WIDEmaxoutside:
            fprintf(qh, 6297, cptr(ferr(qh)), cformat("Qhull precision error (qh_check_maxout): large increase in qh.max_outside during post-processing dist %2.2g (%.1fx).  See warning QH0032/QH0033.  Allow with 'Q12' (allow-wide) and 'Pp'\n"), Float64(maxoutside), Float64(maxoutside / maxoutside_base))
            errexit(qh, qh_ERRwide, maxbestfacet, 0)
        elif not is_true(qh, QH_APPROXhull) and maxoutside_base > (onemerge * WIDEmaxoutside2):
            if maxoutside > (onemerge * WIDEmaxoutside2):
                fprintf(qh, 6298, cptr(ferr(qh)), cformat("Qhull precision error (qh_check_maxout): a facet merge, vertex merge, vertex, or coplanar point produced a wide facet %2.2g (%.1fx). Trace with option 'TWn' to identify the merge.   Allow with 'Q12' (allow-wide)\n"), Float64(maxoutside_base), Float64(maxoutside_base / (onemerge + f64(qh, QH_DISTround))))
                errexit(qh, qh_ERRwide, maxbestfacet, 0)
        elif f64(qh, QH_min_vertex) / minvertex_base > WIDEmaxoutside:
            fprintf(qh, 6354, cptr(ferr(qh)), cformat("Qhull precision error (qh_check_maxout): large increase in qh.min_vertex during post-processing dist %2.2g (%.1fx).  See warning QH7083.  Allow with 'Q12' (allow-wide) and 'Pp'\n"), Float64(f64(qh, QH_min_vertex)), Float64(f64(qh, QH_min_vertex) / minvertex_base))
            errexit(qh, qh_ERRwide, minfacet, 0)
        elif minvertex_base < -(onemerge * WIDEmaxoutside2):
            if f64(qh, QH_min_vertex) < -(onemerge * WIDEmaxoutside2):
                fprintf(qh, 6380, cptr(ferr(qh)), cformat("Qhull precision error (qh_check_maxout): a facet or vertex merge produced a wide facet: v%d below f%d distance %2.2g (%.1fx). Trace with option 'TWn' to identify the merge.  Allow with 'Q12' (allow-wide)\n"), Int32(vertex_id(minvertex)), Int32(facet_id(minfacet)), Float64(mindist), Float64(-f64(qh, QH_min_vertex) / (onemerge + f64(qh, QH_DISTround))))
                errexit(qh, qh_ERRwide, minfacet, 0)

def check_output(qh: UInt64) raises QhullFailure:
    """qh_check_output: checks the topology, flipped facets and convexity of the hull."""
    var i = Array[Int32, 1](fill=0)
    if is_true(qh, QH_STOPcone):
        return
    if is_true(qh, QH_VERIFYoutput) or i32(qh, QH_IStracing) != 0 or is_true(qh, QH_CHECKfrequently):
        checkpolygon(qh, ptr(qh, QH_facet_list))
        checkflipped_all(qh, ptr(qh, QH_facet_list))
        checkconvex(qh, ptr(qh, QH_facet_list), ALGORITHMfault)
    elif not is_true(qh, QH_MERGING) and newstats(qh, Int(i32(qh, QH_qhstat + QHSTAT_precision)), out_ptr(i)):
        checkflipped_all(qh, ptr(qh, QH_facet_list))
        checkconvex(qh, ptr(qh, QH_facet_list), ALGORITHMfault)

def check_point(qh: UInt64, point: UInt64, facet: UInt64, maxoutside_out: RealOut, maxdist_out: RealOut,
                errfacet1_out: SetOut, errfacet2_out: SetOut, errcount_out: IntOut) raises QhullFailure:
    """qh_check_point: reports point if it is above maxoutside of facet."""
    var maxoutside = out_addr(maxoutside_out)
    var maxdist = out_addr(maxdist_out)
    var errfacet1 = out_addr(errfacet1_out)
    var errfacet2 = out_addr(errfacet2_out)
    var errcount = out_addr(errcount_out)
    var dist: Float64
    dist = distplane_value(qh, point, facet)
    if load[Float64](maxdist) < dist:
        store[Float64](maxdist, dist)
    if dist > load[Float64](maxoutside):
        store[Int32](errcount, load[Int32](errcount) + 1)
        if load[UInt64](errfacet1) != facet:
            store[UInt64](errfacet2, load[UInt64](errfacet1))
            store[UInt64](errfacet1, facet)
        if load[Int32](errcount) < MAXcheckpoint:
            var nearest = vertex_bestdist(qh, ptr(facet, FACET_vertices))
            fprintf(qh, 6111, cptr(ferr(qh)), cformat("qhull precision error: point p%d is outside facet f%d, distance= %6.8g maxoutside= %6.8g nearest vertices %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Float64(dist), Float64(load[Float64](maxoutside)), Float64(nearest))

def check_points(qh: UInt64) raises QhullFailure:
    """qh_check_points: checks that all points are below the outer planes of all facets."""
    var errfacet1 = Array[UInt64, 1](fill=0)
    var errfacet2 = Array[UInt64, 1](fill=0)
    var maxoutside = Array[Float64, 1](fill=0)
    var maxdist = Array[Float64, 1](fill=0)
    var errcount = Array[Int32, 1](fill=0)
    var total: Float64
    maxoutside[0] = maxouter(qh)
    maxoutside[0] += f64(qh, QH_DISTround)
    maxdist[0] = -REALmax
    if tracing(qh, 1):
        fprintf(qh, 1025, cptr(ferr(qh)), cformat("qh_check_points: check all points below %2.2g of all facet planes\n"), Float64(maxoutside[0]))
    if i32(qh, QH_num_good) != 0:
        total = Float64(i32(qh, QH_num_good)) * Float64(i32(qh, QH_num_points))
    else:
        total = Float64(i32(qh, QH_num_facets)) * Float64(i32(qh, QH_num_points))
    if total >= VERIFYdirect and not is_true(qh, QH_maxoutdone):
        if is_true(qh, QH_SKIPcheckmax) and is_true(qh, QH_MERGING):
            fprintf(qh, 7075, cptr(ferr(qh)), cformat("qhull input warning: merging without checking outer planes('Q5' or 'Po').  Verify may report that a point is outside of a facet.\n"))
        check_bestdist(qh)
    else:
        var testouter = is_true(qh, QH_maxoutdone)  # qh_MAXoutside is set
        comptime if not qh_QUICKhelp:
            if is_true(qh, QH_MERGEexact):
                fprintf(qh, 7076, cptr(ferr(qh)), cformat("qhull input warning: exact merge ('Qx').  Verify may report that a point is outside of a facet.  See qh-optq.htm#Qx\n"))
            elif is_true(qh, QH_SKIPcheckmax) or is_true(qh, QH_NOnearinside):
                fprintf(qh, 7077, cptr(ferr(qh)), cformat("qhull input warning: no outer plane check ('Q5') or no processing of near-inside points ('Q8').  Verify may report that a point is outside of a facet.\n"))
        if is_true(qh, QH_PRINTprecision):
            var good = cstr("good ") if is_true(qh, QH_ONLYgood) else cstr("")
            if testouter:
                fprintf(qh, 8098, cptr(ferr(qh)), cformat("\nOutput completed.  Verifying that all points are below outer planes of\nall %sfacets.  Will make %2.0f distance computations.\n"), cptr(good), Float64(total))
            else:
                fprintf(qh, 8099, cptr(ferr(qh)), cformat("\nOutput completed.  Verifying that all points are below %2.2g of\nall %sfacets.  Will make %2.0f distance computations.\n"), Float64(maxoutside[0]), cptr(good), Float64(total))
        var facet = ptr(qh, QH_facet_list)
        while facet and ptr(facet, FACET_next):
            var current = facet
            facet = ptr(facet, FACET_next)
            if not flag(current, FACET_good_BIT) and is_true(qh, QH_ONLYgood):
                continue
            if flag(current, FACET_flipped_BIT):
                continue
            if not ptr(current, FACET_normal):
                fprintf(qh, 7061, cptr(ferr(qh)), cformat("qhull warning (qh_check_points): missing normal for facet f%d\n"), Int32(facet_id(current)))
                if not errfacet1[0]:
                    errfacet1[0] = current
                continue
            if testouter:
                maxoutside[0] = f64(current, FACET_maxoutside) + 2 * f64(qh, QH_DISTround)
            errcount[0] = 0
            var dim = UInt64(i32(qh, QH_hull_dim)) * 8
            var point = ptr(qh, QH_first_point)
            var pointtemp = point + UInt64(i32(qh, QH_num_points)) * dim
            while point < pointtemp:
                if point != ptr(qh, QH_GOODpointp):
                    check_point(qh, point, current, out_ptr(maxoutside), out_ptr(maxdist), out_ptr(errfacet1), out_ptr(errfacet2),
                                out_ptr(errcount))
                point += dim
            var pp = first_(ptr(qh, QH_other_points))
            while pp and load[UInt64](pp):
                var other = load[UInt64](pp)
                pp += 8
                if other != ptr(qh, QH_GOODpointp):
                    check_point(qh, other, current, out_ptr(maxoutside), out_ptr(maxdist), out_ptr(errfacet1), out_ptr(errfacet2),
                                out_ptr(errcount))
            if errcount[0] >= MAXcheckpoint:
                fprintf(qh, 6422, cptr(ferr(qh)), cformat("qhull precision error (qh_check_points): %d additional points outside facet f%d, maxdist= %6.8g\n"), Int32(errcount[0] - MAXcheckpoint + 1), Int32(facet_id(current)), Float64(maxdist[0]))
        if maxdist[0] > f64(qh, QH_outside_err):
            fprintf(qh, 6112, cptr(ferr(qh)), cformat("qhull precision error (qh_check_points): a coplanar point is %6.2g from convex hull.  The maximum value(qh.outside_err) is %6.2g\n"), Float64(maxdist[0]), Float64(f64(qh, QH_outside_err)))
            errexit2(qh, qh_ERRprec, errfacet1[0], errfacet2[0])
        elif errfacet1[0] != 0 and f64(qh, QH_outside_err) > REALmax / 2:
            errexit2(qh, qh_ERRprec, errfacet1[0], errfacet2[0])
        if i32(qh, QH_IStracing) != 0:
            fprintf(qh, 21, cptr(ferr(qh)), cformat("qh_check_points: max distance outside %2.2g\n"), Float64(maxdist[0]))

def checkconvex(qh: UInt64, facetlist: UInt64, fault: Int32) raises QhullFailure:
    """qh_checkconvex: checks that each facet is not flipped and that its ridges are convex."""
    var errfacet1 = UInt64(0)
    var errfacet2 = UInt64(0)
    var dist: Float64
    var centrum: UInt64
    var waserror = False
    var centrum_warning = False
    var tempcentrum = False
    var first_nonsimplicial = False
    var tested_simplicial: Bool
    var allsimplicial: Bool
    if is_true(qh, QH_ZEROcentrum):
        if tracing(qh, 1):
            fprintf(qh, 1064, cptr(ferr(qh)), cformat("qh_checkconvex: check that facets are not-flipped and for qh.ZEROcentrum that simplicial vertices are below their neighbor (dist<0.0)\n"))
        first_nonsimplicial = True
    elif not is_true(qh, QH_MERGING):
        if tracing(qh, 1):
            fprintf(qh, 1026, cptr(ferr(qh)), cformat("qh_checkconvex: check that facets are not-flipped and that simplicial vertices are convex by qh.DISTround ('En', 'Rn')\n"))
        first_nonsimplicial = True
    elif tracing(qh, 1):
        fprintf(qh, 1062, cptr(ferr(qh)), cformat("qh_checkconvex: check that facets are not-flipped and that their centrums are convex by qh.DISTround ('En', 'Rn') \n"))
    if not is_true(qh, QH_RERUN):
        set_zval(qh, Zconcaveridges, 0)
        set_zval(qh, Zcoplanarridges, 0)
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        var current = facet
        facet = ptr(facet, FACET_next)
        if flag(current, FACET_flipped_BIT):
            joggle_restart(qh, "flipped facet")
            fprintf(qh, 6113, cptr(ferr(qh)), cformat("qhull precision error: f%d is flipped (interior point is outside)\n"), Int32(facet_id(current)))
            errfacet1 = current
            waserror = True
            continue
        if flag(current, FACET_tricoplanar_BIT):
            continue
        if is_true(qh, QH_MERGING) and (not is_true(qh, QH_ZEROcentrum) or not flag(current, FACET_simplicial_BIT)):
            allsimplicial = False
            tested_simplicial = False
        else:
            allsimplicial = True
            tested_simplicial = True
            var neighbors = ptr(current, FACET_neighbors)
            var neighbor_n = set_size(qh, neighbors) if neighbors else 0
            for neighbor_i in range(Int(neighbor_n)):
                var neighbor = elem(ptr(current, FACET_neighbors), Int32(neighbor_i))
                if flag(neighbor, FACET_tricoplanar_BIT):
                    continue
                if not flag(neighbor, FACET_simplicial_BIT):
                    allsimplicial = False
                    continue
                var vertex = elem(ptr(current, FACET_vertices), Int32(neighbor_i))
                dist = distplane_value(qh, ptr(vertex, VERTEX_point), neighbor)
                if dist >= -f64(qh, QH_DISTround):
                    if fault == DATAfault:
                        joggle_restart(qh, "non-convex initial simplex")
                        if dist > f64(qh, QH_DISTround):
                            fprintf(qh, 6114, cptr(ferr(qh)), cformat("qhull precision error: initial simplex is not convex, since p%d(v%d) is %6.4g above opposite f%d\n"), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(vertex_id(vertex)), Float64(dist), Int32(facet_id(neighbor)))
                        else:
                            fprintf(qh, 6379, cptr(ferr(qh)), cformat("qhull precision error: initial simplex is not convex, since p%d(v%d) is within roundoff of opposite facet f%d (dist %6.4g)\n"), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(vertex_id(vertex)), Int32(facet_id(neighbor)), Float64(dist))
                        errexit(qh, qh_ERRsingular, neighbor, 0)
                    if dist > f64(qh, QH_DISTround):
                        zinc_(qh, Zconcaveridges)
                        joggle_restart(qh, "concave ridge")
                        fprintf(qh, 6115, cptr(ferr(qh)), cformat("qhull precision error: f%d is concave to f%d, since p%d(v%d) is %6.4g above f%d\n"), Int32(facet_id(current)), Int32(facet_id(neighbor)), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(vertex_id(vertex)), Float64(dist), Int32(facet_id(neighbor)))
                        errfacet1 = current
                        errfacet2 = neighbor
                        waserror = True
                    elif is_true(qh, QH_ZEROcentrum):
                        if dist > 0.0:
                            zinc_(qh, Zcoplanarridges)
                            joggle_restart(qh, "coplanar ridge")
                            fprintf(qh, 6116, cptr(ferr(qh)), cformat("qhull precision error: f%d is clearly not convex to f%d, since p%d(v%d) is %6.4g above or coplanar with f%d with qh.ZEROcentrum\n"), Int32(facet_id(current)), Int32(facet_id(neighbor)), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(vertex_id(vertex)), Float64(dist), Int32(facet_id(neighbor)))
                            errfacet1 = current
                            errfacet2 = neighbor
                            waserror = True
                    else:
                        zinc_(qh, Zcoplanarridges)
                        joggle_restart(qh, "coplanar ridge")
                        if i32(qh, QH_IStracing) != 0:
                            fprintf(qh, 22, cptr(ferr(qh)), cformat("qhull precision error: f%d is coplanar to f%d, since p%d(v%d) is within %6.4g of f%d, during p%d\n"), Int32(facet_id(current)), Int32(facet_id(neighbor)), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(vertex_id(vertex)), Float64(dist), Int32(facet_id(neighbor)), Int32(furthest_id(qh)))
        if not allsimplicial:
            if first_nonsimplicial:
                if tracing(qh, 1):
                    fprintf(qh, 1063, cptr(ferr(qh)), cformat("qh_checkconvex: starting with f%d, also check that centrums of non-simplicial ridges are below their neighbors (dist<0.0)\n"), Int32(facet_id(current)))
                first_nonsimplicial = False
            if i32(qh, QH_CENTERtype) == AS_CENTRUM:
                if not ptr(current, FACET_center):
                    set_ptr(current, FACET_center, getcentrum(qh, current))
                centrum = ptr(current, FACET_center)
            else:
                if not centrum_warning and not flag(current, FACET_simplicial_BIT):
                    centrum_warning = True
                    fprintf(qh, 7062, cptr(ferr(qh)), cformat("qhull warning: recomputing centrums for convexity test.  This may lead to false, precision errors.\n"))
                centrum = getcentrum(qh, current)
                tempcentrum = True
            var np = first_(ptr(current, FACET_neighbors))
            while np and load[UInt64](np):
                var neighbor = load[UInt64](np)
                np += 8
                if flag(neighbor, FACET_simplicial_BIT) and tested_simplicial:
                    continue
                if flag(neighbor, FACET_tricoplanar_BIT):
                    continue
                zinc_(qh, Zdistconvex)
                dist = distplane_value(qh, centrum, neighbor)
                if dist > f64(qh, QH_DISTround):
                    zinc_(qh, Zconcaveridges)
                    joggle_restart(qh, "concave ridge")
                    fprintf(qh, 6117, cptr(ferr(qh)), cformat("qhull precision error: f%d is concave to f%d.  Centrum of f%d is %6.4g above f%d\n"), Int32(facet_id(current)), Int32(facet_id(neighbor)), Int32(facet_id(current)), Float64(dist), Int32(facet_id(neighbor)))
                    errfacet1 = current
                    errfacet2 = neighbor
                    waserror = True
                elif dist >= 0.0:
                    zinc_(qh, Zcoplanarridges)
                    joggle_restart(qh, "coplanar ridge")
                    fprintf(qh, 6118, cptr(ferr(qh)), cformat("qhull precision error: f%d is coplanar or concave to f%d.  Centrum of f%d is %6.4g above f%d\n"), Int32(facet_id(current)), Int32(facet_id(neighbor)), Int32(facet_id(current)), Float64(dist), Int32(facet_id(neighbor)))
                    errfacet1 = current
                    errfacet2 = neighbor
                    waserror = True
            if tempcentrum:
                mem_free(qh, centrum, i32(qh, QH_normal_size))
    if waserror and not is_true(qh, QH_FORCEoutput):
        errexit2(qh, qh_ERRprec, errfacet1, errfacet2)

def checkfacet(qh: UInt64, facet: UInt64, newmerge: UInt32, waserrorp_out: BoolOut) raises QhullFailure:
    """qh_checkfacet: checks the consistency of facet (sets, neighbors, ridges, vertex order); sets *waserrorp
    on an error."""
    var waserrorp = out_addr(waserrorp_out)
    var errother = UInt64(0)
    var errridge = UInt64(0)
    var previousid: UInt32 = 0x7FFFFFFF  # INT_MAX
    var waserror = False
    var last_v = i32(qh, QH_hull_dim) - 2
    var fid = facet_id(facet)
    if tracing(qh, 4):
        fprintf(qh, 4088, cptr(ferr(qh)), cformat("qh_checkfacet: check f%d newmerge? %d\n"), Int32(fid), Int32(newmerge))
    if u32(facet, FACET_id) >= u32(qh, QH_facet_id):
        fprintf(qh, 6414, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): unknown facet id f%d >= qh.facet_id (%d)\n"), Int32(fid), Int32(u32(qh, QH_facet_id)))
        waserror = True
    if u32(facet, FACET_visitid) > u32(qh, QH_visit_id):
        fprintf(qh, 6415, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): expecting f%d.visitid <= qh.visit_id (%d).  Got visitid %d\n"), Int32(fid), Int32(u32(qh, QH_visit_id)), Int32(u32(facet, FACET_visitid)))
        waserror = True
    if flag(facet, FACET_visible_BIT) and not is_true(qh, QH_NEWtentative):
        fprintf(qh, 6119, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): facet f%d is on qh.visible_list\n"), Int32(fid))
        errexit(qh, qh_ERRqhull, facet, 0)
    if (flag(facet, FACET_redundant_BIT) and not flag(facet, FACET_visible_BIT)
            and set_size(qh, ptr(qh, QH_degen_mergeset)) == 0):
        fprintf(qh, 6399, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): redundant facet f%d not on qh.visible_list\n"), Int32(fid))
        waserror = True
    if (flag(facet, FACET_degenerate_BIT) and not flag(facet, FACET_visible_BIT)
            and set_size(qh, ptr(qh, QH_degen_mergeset)) == 0):
        fprintf(qh, 6400, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): degenerate facet f%d is not on qh.visible_list and qh.degen_mergeset is empty\n"), Int32(fid))
        waserror = True
    if not ptr(facet, FACET_normal):
        fprintf(qh, 6120, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): facet f%d does not have a normal\n"), Int32(fid))
        waserror = True
    if not flag(facet, FACET_newfacet_BIT):
        if flag(facet, FACET_dupridge_BIT):
            fprintf(qh, 6349, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): f%d is 'dupridge' but it is not a newfacet on qh.newfacet_list f%d\n"), Int32(fid), Int32(getid_(ptr(qh, QH_newfacet_list))))
            waserror = True
        if flag(facet, FACET_newmerge_BIT):
            fprintf(qh, 6383, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): f%d is 'newmerge' but it is not a newfacet on qh.newfacet_list f%d.  Missing call to qh_reducevertices\n"), Int32(fid), Int32(getid_(ptr(qh, QH_newfacet_list))))
            waserror = True
    var uid = u32(facet, FACET_id)
    set_check(qh, ptr(facet, FACET_vertices), cstr("vertices for f"), uid)
    set_check(qh, ptr(facet, FACET_ridges), cstr("ridges for f"), uid)
    set_check(qh, ptr(facet, FACET_outsideset), cstr("outsideset for f"), uid)
    set_check(qh, ptr(facet, FACET_coplanarset), cstr("coplanarset for f"), uid)
    set_check(qh, ptr(facet, FACET_neighbors), cstr("neighbors for f"), uid)
    var vp = first_(ptr(facet, FACET_vertices))
    while vp and load[UInt64](vp):
        var vertex = load[UInt64](vp)
        vp += 8
        if flag(vertex, VERTEX_deleted_BIT):
            fprintf(qh, 6121, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): deleted vertex v%d in f%d\n"), Int32(vertex_id(vertex)), Int32(fid))
            errprint(qh, cstr("ERRONEOUS"), 0, 0, 0, vertex)
            waserror = True
        if u32(vertex, VERTEX_id) >= previousid:
            fprintf(qh, 6122, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): vertices of f%d are not in descending id order at v%d\n"), Int32(fid), Int32(vertex_id(vertex)))
            waserror = True
            break
        previousid = u32(vertex, VERTEX_id)
    var numneighbors = set_size(qh, ptr(facet, FACET_neighbors))
    var numvertices = set_size(qh, ptr(facet, FACET_vertices))
    var numridges = set_size(qh, ptr(facet, FACET_ridges))
    var dim = i32(qh, QH_hull_dim)
    var degenerate = flag(facet, FACET_degenerate_BIT)
    var redundant = flag(facet, FACET_redundant_BIT)
    if flag(facet, FACET_simplicial_BIT):
        if numvertices + numneighbors != 2 * dim and not degenerate and not redundant:
            fprintf(qh, 6123, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): for simplicial facet f%d, #vertices %d + #neighbors %d != 2*qh->hull_dim\n"), Int32(fid), Int32(numvertices), Int32(numneighbors))
            set_print(qh, ferr(qh), cstr(""), ptr(facet, FACET_neighbors))
            waserror = True
    else:
        if (newmerge == 0 and (numvertices < dim or numneighbors < dim) and not degenerate and not redundant):
            fprintf(qh, 6124, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): for facet f%d, #vertices %d or #neighbors %d < qh->hull_dim\n"), Int32(fid), Int32(numvertices), Int32(numneighbors))
            waserror = True
        if (numridges < numneighbors
                or (dim == 3 and numvertices > numridges and not is_true(qh, QH_NEWfacets))
                or (dim == 2 and numridges + numvertices + numneighbors != 6)):
            if not degenerate and not redundant:
                fprintf(qh, 6125, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): for facet f%d, #ridges %d < #neighbors %d or(3-d) > #vertices %d or(2-d) not all 2\n"), Int32(fid), Int32(numridges), Int32(numneighbors), Int32(numvertices))
                waserror = True
    var np = first_(ptr(facet, FACET_neighbors))
    while np and load[UInt64](np):
        var neighbor = load[UInt64](np)
        np += 8
        if neighbor == qh_MERGEridge or neighbor == qh_DUPLICATEridge:
            fprintf(qh, 6126, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): facet f%d still has a MERGEridge or DUPLICATEridge neighbor\n"), Int32(fid))
            errexit(qh, qh_ERRqhull, facet, 0)
        if flag(neighbor, FACET_visible_BIT):
            fprintf(qh, 6401, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): facet f%d has deleted neighbor f%d (qh.visible_list)\n"), Int32(fid), Int32(facet_id(neighbor)))
            errother = neighbor
            waserror = True
        set_flag(neighbor, FACET_seen_BIT, True)
    np = first_(ptr(facet, FACET_neighbors))
    while np and load[UInt64](np):
        var neighbor = load[UInt64](np)
        np += 8
        if set_in(ptr(neighbor, FACET_neighbors), facet) == 0:
            fprintf(qh, 6127, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): facet f%d has neighbor f%d, but f%d does not have neighbor f%d\n"), Int32(fid), Int32(facet_id(neighbor)), Int32(facet_id(neighbor)), Int32(fid))
            errother = neighbor
            waserror = True
        if not flag(neighbor, FACET_seen_BIT):
            fprintf(qh, 6128, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): facet f%d has a duplicate neighbor f%d\n"), Int32(fid), Int32(facet_id(neighbor)))
            errother = neighbor
            waserror = True
        set_flag(neighbor, FACET_seen_BIT, False)
    var rp = first_(ptr(facet, FACET_ridges))
    while rp and load[UInt64](rp):
        var ridge = load[UInt64](rp)
        rp += 8
        set_check(qh, ptr(ridge, RIDGE_vertices), cstr("vertices for r"), u32(ridge, RIDGE_id))
        set_flag(ridge, RIDGE_seen_BIT, False)
    rp = first_(ptr(facet, FACET_ridges))
    while rp and load[UInt64](rp):
        var ridge = load[UInt64](rp)
        rp += 8
        if flag(ridge, RIDGE_seen_BIT):
            fprintf(qh, 6129, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): facet f%d has a duplicate ridge r%d\n"), Int32(fid), Int32(ridge_id(ridge)))
            errridge = ridge
            waserror = True
        set_flag(ridge, RIDGE_seen_BIT, True)
        var numRvertices = set_size(qh, ptr(ridge, RIDGE_vertices))
        if numRvertices != dim - 1:
            fprintf(qh, 6130, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): ridge between f%d and f%d has %d vertices\n"), Int32(facet_id(ptr(ridge, RIDGE_top))), Int32(facet_id(ptr(ridge, RIDGE_bottom))), Int32(numRvertices))
            errridge = ridge
            waserror = True
        var neighbor = otherfacet_(ridge, facet)
        set_flag(neighbor, FACET_seen_BIT, True)
        if set_in(ptr(facet, FACET_neighbors), neighbor) == 0:
            fprintf(qh, 6131, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): for facet f%d, neighbor f%d of ridge r%d not in facet\n"), Int32(fid), Int32(facet_id(neighbor)), Int32(ridge_id(ridge)))
            errridge = ridge
            waserror = True
        if not flag(facet, FACET_newfacet_BIT) and not flag(neighbor, FACET_newfacet_BIT):
            if (not flag(ridge, RIDGE_tested_BIT)) or flag(ridge, RIDGE_nonconvex_BIT) or flag(ridge, RIDGE_mergevertex_BIT):
                fprintf(qh, 6384, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): ridge r%d is nonconvex (%d), mergevertex (%d) or not tested (%d) for facet f%d, neighbor f%d\n"), Int32(ridge_id(ridge)), Int32(flag(ridge, RIDGE_nonconvex_BIT)), Int32(flag(ridge, RIDGE_mergevertex_BIT)), Int32(flag(ridge, RIDGE_tested_BIT)), Int32(fid), Int32(facet_id(neighbor)))
                errridge = ridge
                waserror = True
    if not flag(facet, FACET_simplicial_BIT):
        np = first_(ptr(facet, FACET_neighbors))
        while np and load[UInt64](np):
            var neighbor = load[UInt64](np)
            np += 8
            if not flag(neighbor, FACET_seen_BIT):
                fprintf(qh, 6132, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): facet f%d does not have a ridge for neighbor f%d\n"), Int32(fid), Int32(facet_id(neighbor)))
                errother = neighbor
                waserror = True
            var intersection = Array[UInt64, 1](fill=vertexintersect_new(qh, ptr(facet, FACET_vertices),
                                                                         ptr(neighbor, FACET_vertices)))
            set_temppush(qh, intersection[0])
            vp = first_(ptr(facet, FACET_vertices))
            while vp and load[UInt64](vp):
                var vertex = load[UInt64](vp)
                vp += 8
                set_flag(vertex, VERTEX_seen_BIT, False)
                set_flag(vertex, VERTEX_seen2_BIT, False)
            vp = first_(intersection[0])
            while vp and load[UInt64](vp):
                set_flag(load[UInt64](vp), VERTEX_seen_BIT, True)
                vp += 8
            rp = first_(ptr(facet, FACET_ridges))
            while rp and load[UInt64](rp):
                var ridge = load[UInt64](rp)
                rp += 8
                if neighbor != otherfacet_(ridge, facet):
                    continue
                vp = first_(ptr(ridge, RIDGE_vertices))
                while vp and load[UInt64](vp):
                    var vertex = load[UInt64](vp)
                    vp += 8
                    if not flag(vertex, VERTEX_seen_BIT):
                        fprintf(qh, 6133, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): vertex v%d in r%d not in f%d intersect f%d\n"), Int32(vertex_id(vertex)), Int32(ridge_id(ridge)), Int32(fid), Int32(facet_id(neighbor)))
                        errexit(qh, qh_ERRqhull, facet, ridge)
                    set_flag(vertex, VERTEX_seen2_BIT, True)
            if newmerge == 0:
                vp = first_(intersection[0])
                while vp and load[UInt64](vp):
                    var vertex = load[UInt64](vp)
                    vp += 8
                    if not flag(vertex, VERTEX_seen2_BIT):
                        if not is_true(qh, QH_MERGING):
                            fprintf(qh, 6420, cptr(ferr(qh)), cformat("qhull topology error (qh_checkfacet): vertex v%d in f%d intersect f%d but not in a ridge.  Last point was p%d\n"), Int32(vertex_id(vertex)), Int32(fid), Int32(facet_id(neighbor)), Int32(furthest_id(qh)))
                            if not is_true(qh, QH_FORCEoutput):
                                errprint(qh, cstr("ERRONEOUS"), facet, neighbor, 0, vertex)
                                errexit(qh, qh_ERRtopology, 0, 0)
                        elif tracing(qh, 4):
                            fprintf(qh, 4025, cptr(ferr(qh)), cformat("qh_checkfacet: vertex v%d in f%d intersect f%d but not in a ridge.  Repaired by qh_remove_extravertices in qh_reducevertices\n"), Int32(vertex_id(vertex)), Int32(fid), Int32(facet_id(neighbor)))
            set_tempfree(qh, out_ptr(intersection))
    else:
        np = first_(ptr(facet, FACET_neighbors))
        while np and load[UInt64](np):
            var neighbor = load[UInt64](np)
            np += 8
            if flag(neighbor, FACET_simplicial_BIT) and not degenerate and not flag(neighbor, FACET_degenerate_BIT):
                var skip_a = set_index_(ptr(facet, FACET_neighbors), np)
                var skip_b = set_index(ptr(neighbor, FACET_neighbors), facet)
                if (skip_a < 0 or skip_b < 0
                        or set_equal_skip(ptr(facet, FACET_vertices), skip_a, ptr(neighbor, FACET_vertices), skip_b) == 0):
                    fprintf(qh, 6135, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): facet f%d skip %d and neighbor f%d skip %d do not match \n"), Int32(fid), Int32(skip_a), Int32(facet_id(neighbor)), Int32(skip_b))
                    errother = neighbor
                    waserror = True
    if (newmerge == 0 and is_true(qh, QH_CHECKduplicates) and dim < 5
            and (i32(qh, QH_IStracing) > 2 or is_true(qh, QH_CHECKfrequently))):
        var ridges = ptr(facet, FACET_ridges)
        var ridge_n = set_size(qh, ridges) if ridges else 0
        for ridge_i in range(Int(ridge_n)):
            var ridge = elem(ridges, Int32(ridge_i))
            if not flag(ridge, RIDGE_mergevertex_BIT):
                for i in range(ridge_i + 1, Int(ridge_n)):
                    var ridge2 = elem(ridges, Int32(i))
                    if elem(ptr(ridge, RIDGE_vertices), last_v) == elem(ptr(ridge2, RIDGE_vertices), last_v):
                        if elem(ptr(ridge, RIDGE_vertices), 0) == elem(ptr(ridge2, RIDGE_vertices), 0):
                            if set_equal(ptr(ridge, RIDGE_vertices), ptr(ridge2, RIDGE_vertices)) != 0:
                                fprintf(qh, 6294, cptr(ferr(qh)), cformat("qhull internal error (qh_checkfacet): ridges r%d and r%d (f%d) have the same vertices\n"), Int32(ridge_id(ridge)), Int32(ridge_id(ridge2)), Int32(fid))
                                errridge = ridge
                                waserror = True
    if waserror:
        errprint(qh, cstr("ERRONEOUS"), facet, errother, errridge, 0)
        store[UInt32](waserrorp, 1)

def checkflipped_all(qh: UInt64, facetlist: UInt64) raises QhullFailure:
    """qh_checkflipped_all: checks that no facet of facetlist is flipped."""
    var waserror = False
    var dist = Array[Float64, 1](fill=0)
    if facetlist == ptr(qh, QH_facet_list):
        set_zval(qh, Zflippedfacets, 0)
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        if ptr(facet, FACET_normal) and checkflipped(qh, facet, out_ptr(dist), bool_u32(not ALL)) == 0:
            fprintf(qh, 6136, cptr(ferr(qh)), cformat("qhull precision error: facet f%d is flipped, distance= %6.12g\n"), Int32(facet_id(facet)), Float64(dist[0]))
            if not is_true(qh, QH_FORCEoutput):
                errprint(qh, cstr("ERRONEOUS"), facet, 0, 0, 0)
                waserror = True
        facet = ptr(facet, FACET_next)
    if waserror:
        fprintf(qh, 8101, cptr(ferr(qh)), cformat("\nA flipped facet occurs when its distance to the interior point is\ngreater than or equal to %2.2g, the maximum roundoff error.\n"), Float64(-f64(qh, QH_DISTround)))
        errexit(qh, qh_ERRprec, 0, 0)

def checklists(qh: UInt64, facetlist_in: UInt64) raises QhullFailure -> UInt32:
    """qh_checklists: checks the links of facetlist and qh.vertex_list (no loops, previous links, known ids);
    truncates a list at a bad element.  Returns False on an error."""
    var facetlist = facetlist_in
    var errorfacet = UInt64(0)
    var errorfacet2 = UInt64(0)
    var errorvertex = UInt64(0)
    var waserror = False
    var newseen = False
    var nextseen = False
    var newvertexseen = False
    var visibleseen = False
    var vertexlist = ptr(qh, QH_vertex_list)
    var previousvertex = UInt64(0)
    if facetlist == ptr(qh, QH_newfacet_list) or facetlist == ptr(qh, QH_visible_list):
        if tracing(qh, 2):
            fprintf(qh, 2110, cptr(ferr(qh)), cformat("qh_checklists: check qh.%s_list f%d and qh.vertex_list v%d\n"), cptr(cstr("newfacet") if facetlist == ptr(qh, QH_newfacet_list) else cstr("visible")), Int32(facet_id(facetlist)), Int32(vgetid_(vertexlist)))
    elif tracing(qh, 2):
        fprintf(qh, 2111, cptr(ferr(qh)), cformat("qh_checklists: check %slist f%d and qh.vertex_list v%d\n"), cptr(cstr("qh.facet_") if facetlist == ptr(qh, QH_facet_list) else cstr("facet")), Int32(getid_(facetlist)), Int32(vgetid_(vertexlist)))
    if facetlist:
        var tail = ptr(qh, QH_facet_tail)
        if tail == 0 or u32(tail, FACET_id) != 0 or ptr(tail, FACET_next) != 0:
            fprintf(qh, 6397, cptr(ferr(qh)), cformat("qhull internal error (qh_checklists): either qh.facet_tail f%d is NULL, or its id is not 0, or its next is not NULL\n"), Int32(getid_(tail)))
            errexit(qh, qh_ERRqhull, tail, 0)
        var previousfacet = UInt64(0) if facetlist == ptr(qh, QH_facet_list) else ptr(facetlist, FACET_previous)
        set_u32(qh, QH_visit_id, u32(qh, QH_visit_id) + 1)
        var visit_id = u32(qh, QH_visit_id)
        var facet = facetlist
        while facet and ptr(facet, FACET_next):
            if u32(facet, FACET_visitid) >= visit_id or u32(facet, FACET_id) >= u32(qh, QH_facet_id):
                waserror = True
                errorfacet = facet
                errorfacet2 = previousfacet
                if u32(facet, FACET_visitid) == visit_id:
                    fprintf(qh, 6039, cptr(ferr(qh)), cformat("qhull internal error (qh_checklists): f%d already in facetlist causing an infinite loop ... f%d > f%d ... > f%d > f%d.  Truncate facetlist at f%d\n"), Int32(facet_id(facet)), Int32(facet_id(facet)), Int32(facet_id(ptr(facet, FACET_next))), Int32(getid_(previousfacet)), Int32(facet_id(facet)), Int32(getid_(previousfacet)))
                else:
                    fprintf(qh, 6350, cptr(ferr(qh)), cformat("qhull internal error (qh_checklists): unknown or overwritten facet f%d, either id >= qh.facet_id (%d) or f.visitid %u > qh.visit_id %u.  Facetlist terminated at previous facet f%d\n"), Int32(facet_id(facet)), Int32(u32(qh, QH_facet_id)), UInt32(u32(facet, FACET_visitid)), UInt32(visit_id), Int32(getid_(previousfacet)))
                if previousfacet:
                    set_ptr(previousfacet, FACET_next, ptr(qh, QH_facet_tail))
                else:
                    facetlist = ptr(qh, QH_facet_tail)
                break
            set_u32(facet, FACET_visitid, visit_id)
            if ptr(facet, FACET_previous) != previousfacet:
                fprintf(qh, 6416, cptr(ferr(qh)), cformat("qhull internal error (qh_checklists): expecting f%d.previous == f%d.  Got f%d\n"), Int32(facet_id(facet)), Int32(getid_(previousfacet)), Int32(getid_(ptr(facet, FACET_previous))))
                waserror = True
                errorfacet = facet
                errorfacet2 = ptr(facet, FACET_previous)
            previousfacet = facet
            if facetlist == ptr(qh, QH_facet_list):
                if facet == ptr(qh, QH_visible_list):
                    if newseen:
                        fprintf(qh, 6285, cptr(ferr(qh)), cformat("qhull internal error (qh_checklists): qh.visible_list f%d is after qh.newfacet_list f%d.  It should be at, before, or NULL\n"), Int32(facet_id(facet)), Int32(getid_(ptr(qh, QH_newfacet_list))))
                        waserror = True
                        errorfacet = facet
                        errorfacet2 = ptr(qh, QH_newfacet_list)
                    visibleseen = True
                if facet == ptr(qh, QH_newfacet_list):
                    newseen = True
                if facet == ptr(qh, QH_facet_next):
                    nextseen = True
            facet = ptr(facet, FACET_next)
        if facetlist == ptr(qh, QH_facet_list):
            var fnext = ptr(qh, QH_facet_next)
            var fnew = ptr(qh, QH_newfacet_list)
            var fvisible = ptr(qh, QH_visible_list)
            if not nextseen and fnext != 0 and ptr(fnext, FACET_next) != 0:
                fprintf(qh, 6369, cptr(ferr(qh)), cformat("qhull internal error (qh_checklists): qh.facet_next f%d for qh_addpoint is not on qh.facet_list f%d\n"), Int32(facet_id(fnext)), Int32(facet_id(facetlist)))
                waserror = True
                errorfacet = fnext
                errorfacet2 = facetlist
            if not newseen and fnew != 0 and ptr(fnew, FACET_next) != 0:
                fprintf(qh, 6286, cptr(ferr(qh)), cformat("qhull internal error (qh_checklists): qh.newfacet_list f%d is not on qh.facet_list f%d\n"), Int32(facet_id(fnew)), Int32(facet_id(facetlist)))
                waserror = True
                errorfacet = fnew
                errorfacet2 = facetlist
            if not visibleseen and fvisible != 0 and ptr(fvisible, FACET_next) != 0:
                fprintf(qh, 6138, cptr(ferr(qh)), cformat("qhull internal error (qh_checklists): qh.visible_list f%d is not on qh.facet_list f%d\n"), Int32(facet_id(fvisible)), Int32(facet_id(facetlist)))
                waserror = True
                errorfacet = fvisible
                errorfacet2 = facetlist
    if vertexlist:
        var vtail = ptr(qh, QH_vertex_tail)
        if vtail == 0 or u32(vtail, VERTEX_id) != 0 or ptr(vtail, VERTEX_next) != 0:
            fprintf(qh, 6366, cptr(ferr(qh)), cformat("qhull internal error (qh_checklists): either qh.vertex_tail v%d is NULL, or its id is not 0, or its next is not NULL\n"), Int32(vgetid_(vtail)))
            errprint(qh, cstr("ERRONEOUS"), errorfacet, errorfacet2, 0, vtail)
            errexit(qh, qh_ERRqhull, 0, 0)
        set_u32(qh, QH_vertex_visit, u32(qh, QH_vertex_visit) + 1)
        var vertex_visit = u32(qh, QH_vertex_visit)
        var vertex = vertexlist
        while vertex and ptr(vertex, VERTEX_next):
            if u32(vertex, VERTEX_visitid) >= vertex_visit or u32(vertex, VERTEX_id) >= u32(qh, QH_vertex_id):
                waserror = True
                errorvertex = vertex
                if u32(vertex, VERTEX_visitid) == u32(qh, QH_visit_id):
                    fprintf(qh, 6367, cptr(ferr(qh)), cformat("qhull internal error (qh_checklists): v%d already in vertexlist causing an infinite loop ... v%d > v%d ... > v%d > v%d.  Truncate vertexlist at v%d\n"), Int32(vertex_id(vertex)), Int32(vertex_id(vertex)), Int32(vertex_id(ptr(vertex, VERTEX_next))), Int32(vgetid_(previousvertex)), Int32(vertex_id(vertex)), Int32(vgetid_(previousvertex)))
                else:
                    fprintf(qh, 6368, cptr(ferr(qh)), cformat("qhull internal error (qh_checklists): unknown or overwritten vertex v%d, either id >= qh.vertex_id (%d) or v.visitid %u > qh.visit_id %u.  vertexlist terminated at previous vertex v%d\n"), Int32(vertex_id(vertex)), Int32(u32(qh, QH_vertex_id)), UInt32(u32(vertex, VERTEX_visitid)), UInt32(u32(qh, QH_visit_id)), Int32(vgetid_(previousvertex)))
                if previousvertex:
                    set_ptr(previousvertex, VERTEX_next, ptr(qh, QH_vertex_tail))
                # else: C sets its local vertexlist to qh.vertex_tail, a dead store
                break
            set_u32(vertex, VERTEX_visitid, vertex_visit)
            if ptr(vertex, VERTEX_previous) != previousvertex:
                fprintf(qh, 6427, cptr(ferr(qh)), cformat("qhull internal error (qh_checklists): expecting v%d.previous == v%d.  Got v%d\n"), Int32(vertex_id(vertex)), Int32(vgetid_(previousvertex)), Int32(vgetid_(ptr(vertex, VERTEX_previous))))
                waserror = True
                errorvertex = vertex
            previousvertex = vertex
            if vertex == ptr(qh, QH_newvertex_list):
                newvertexseen = True
            vertex = ptr(vertex, VERTEX_next)
        var vnew = ptr(qh, QH_newvertex_list)
        if not newvertexseen and vnew != 0 and ptr(vnew, VERTEX_next) != 0:
            fprintf(qh, 6287, cptr(ferr(qh)), cformat("qhull internal error (qh_checklists): new vertex list v%d is not on vertex list\n"), Int32(vertex_id(vnew)))
            waserror = True
            errorvertex = vnew
    if waserror:
        errprint(qh, cstr("ERRONEOUS"), errorfacet, errorfacet2, 0, errorvertex)
        return 0
    return 1

def checkpolygon(qh: UInt64, facetlist: UInt64) raises QhullFailure:
    """qh_checkpolygon: checks the consistency of facetlist (facets, vertices, neighbor counts); errexit on an
    error."""
    var errorfacet = UInt64(0)
    var errorfacet2 = UInt64(0)
    var numfacets: Int32 = 0
    var numvertices: Int32 = 0
    var numridges: Int32 = 0
    var totvneighbors: Int32 = 0
    var totfacetvertices: Int32 = 0
    var waserror = Array[UInt32, 1](fill=0)
    var newseen = False
    var newvertexseen = False
    var nextseen = False
    var visibleseen = False
    var checkfacet_now: Bool
    if tracing(qh, 1):
        fprintf(qh, 1027, cptr(ferr(qh)), cformat("qh_checkpolygon: check all facets from f%d, qh.NEWtentative? %d\n"), Int32(facet_id(facetlist)), Int32(i32(qh, QH_NEWtentative)))
    if checklists(qh, facetlist) == 0:
        waserror[0] = 1
        fprintf(qh, 6374, cptr(ferr(qh)), cformat("qhull internal error: qh_checklists failed in qh_checkpolygon\n"))
        if i32(qh, QH_num_facets) < 4000:
            printlists(qh)
    if facetlist != ptr(qh, QH_facet_list) or is_true(qh, QH_ONLYgood):
        nextseen = True
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        if facet == ptr(qh, QH_visible_list):
            visibleseen = True
        if facet == ptr(qh, QH_newfacet_list):
            newseen = True
        if flag(facet, FACET_newfacet_BIT) and not newseen and not visibleseen:
            fprintf(qh, 6289, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): f%d is 'newfacet' but it is not on qh.newfacet_list f%d or visible_list f%d\n"), Int32(facet_id(facet)), Int32(getid_(ptr(qh, QH_newfacet_list))), Int32(getid_(ptr(qh, QH_visible_list))))
            errexit(qh, qh_ERRqhull, facet, 0)
        if not flag(facet, FACET_newfacet_BIT) and newseen:
            fprintf(qh, 6292, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): f%d is on qh.newfacet_list f%d but it is not 'newfacet'\n"), Int32(facet_id(facet)), Int32(getid_(ptr(qh, QH_newfacet_list))))
            errexit(qh, qh_ERRqhull, facet, 0)
        if flag(facet, FACET_visible_BIT) != (visibleseen and not newseen):
            if flag(facet, FACET_visible_BIT):
                fprintf(qh, 6290, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): f%d is 'visible' but it is not on qh.visible_list f%d\n"), Int32(facet_id(facet)), Int32(getid_(ptr(qh, QH_visible_list))))
            else:
                fprintf(qh, 6291, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): f%d is on qh.visible_list f%d but it is not 'visible'\n"), Int32(facet_id(facet)), Int32(facet_id(ptr(qh, QH_newfacet_list))))
            errexit(qh, qh_ERRqhull, facet, 0)
        if is_true(qh, QH_NEWtentative):
            checkfacet_now = not flag(facet, FACET_newfacet_BIT)
        else:
            checkfacet_now = not flag(facet, FACET_visible_BIT)
        if checkfacet_now:
            if not nextseen:
                if facet == ptr(qh, QH_facet_next):
                    nextseen = True
                elif set_size(qh, ptr(facet, FACET_outsideset)):
                    if not is_true(qh, QH_NARROWhull) or f64(facet, FACET_furthestdist) >= f64(qh, QH_MINoutside):
                        fprintf(qh, 6137, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): f%d has outside points before qh.facet_next f%d\n"), Int32(facet_id(facet)), Int32(getid_(ptr(qh, QH_facet_next))))
                        errexit2(qh, qh_ERRqhull, facet, ptr(qh, QH_facet_next))
            numfacets += 1
            checkfacet(qh, facet, 0, out_ptr(waserror))
        elif flag(facet, FACET_visible_BIT) and is_true(qh, QH_NEWfacets):
            if set_size(qh, ptr(facet, FACET_neighbors)) != 0 or set_size(qh, ptr(facet, FACET_ridges)) != 0:
                fprintf(qh, 6376, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): expecting empty f.neighbors and f.ridges for visible facet f%d.  Got %d neighbors and %d ridges\n"), Int32(facet_id(facet)), Int32(set_size(qh, ptr(facet, FACET_neighbors))), Int32(set_size(qh, ptr(facet, FACET_ridges))))
                errexit(qh, qh_ERRqhull, facet, 0)
        facet = ptr(facet, FACET_next)
    var vertexlist: UInt64
    if facetlist == ptr(qh, QH_facet_list):
        vertexlist = ptr(qh, QH_vertex_list)
    elif facetlist == ptr(qh, QH_newfacet_list):
        vertexlist = ptr(qh, QH_newvertex_list)
    else:
        vertexlist = 0
    var vertex = vertexlist
    while vertex and ptr(vertex, VERTEX_next):
        checkvertex(qh, vertex, 0, out_ptr(waserror))
        if vertex == ptr(qh, QH_newvertex_list):
            newvertexseen = True
        set_flag(vertex, VERTEX_seen_BIT, False)
        set_u32(vertex, VERTEX_visitid, 0)
        if flag(vertex, VERTEX_newfacet_BIT) and not newvertexseen and not flag(vertex, VERTEX_deleted_BIT):
            fprintf(qh, 6288, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): v%d is 'newfacet' but it is not on new vertex list v%d\n"), Int32(vertex_id(vertex)), Int32(vgetid_(ptr(qh, QH_newvertex_list))))
            errexit(qh, qh_ERRqhull, ptr(qh, QH_visible_list), 0)
        vertex = ptr(vertex, VERTEX_next)
    facet = facetlist
    while facet and ptr(facet, FACET_next):
        if flag(facet, FACET_visible_BIT):
            facet = ptr(facet, FACET_next)
            continue
        if flag(facet, FACET_simplicial_BIT):
            numridges += i32(qh, QH_hull_dim)
        else:
            numridges += set_size(qh, ptr(facet, FACET_ridges))
        var vp = first_(ptr(facet, FACET_vertices))
        while vp and load[UInt64](vp):
            vertex = load[UInt64](vp)
            vp += 8
            set_u32(vertex, VERTEX_visitid, u32(vertex, VERTEX_visitid) + 1)
            if not flag(vertex, VERTEX_seen_BIT):
                set_flag(vertex, VERTEX_seen_BIT, True)
                numvertices += 1
                if point_id(qh, ptr(vertex, VERTEX_point)) == qh_IDunknown:
                    fprintf(qh, 6139, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): unknown point %p for vertex v%d first_point %p\n"), cptr(ptr(vertex, VERTEX_point)), Int32(vertex_id(vertex)), cptr(ptr(qh, QH_first_point)))
                    waserror[0] = 1
        facet = ptr(facet, FACET_next)
    set_u32(qh, QH_vertex_visit, u32(qh, QH_vertex_visit) + UInt32(numfacets))
    if facetlist == ptr(qh, QH_facet_list):
        if numfacets != i32(qh, QH_num_facets) - i32(qh, QH_num_visible):
            fprintf(qh, 6140, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): actual number of facets is %d, cumulative facet count is %d - %d visible facets\n"), Int32(numfacets), Int32(i32(qh, QH_num_facets)), Int32(i32(qh, QH_num_visible)))
            waserror[0] = 1
        set_u32(qh, QH_vertex_visit, u32(qh, QH_vertex_visit) + 1)
        if is_true(qh, QH_VERTEXneighbors):
            vertex = ptr(qh, QH_vertex_list)
            while vertex and ptr(vertex, VERTEX_next):
                if not ptr(vertex, VERTEX_neighbors):
                    fprintf(qh, 6407, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): missing vertex neighbors for v%d\n"), Int32(vertex_id(vertex)))
                    waserror[0] = 1
                set_check(qh, ptr(vertex, VERTEX_neighbors), cstr("neighbors for v"), u32(vertex, VERTEX_id))
                if not flag(vertex, VERTEX_deleted_BIT):
                    totvneighbors += set_size(qh, ptr(vertex, VERTEX_neighbors))
                vertex = ptr(vertex, VERTEX_next)
            facet = facetlist
            while facet and ptr(facet, FACET_next):
                if not flag(facet, FACET_visible_BIT):
                    totfacetvertices += set_size(qh, ptr(facet, FACET_vertices))
                facet = ptr(facet, FACET_next)
            if totvneighbors != totfacetvertices:
                fprintf(qh, 6141, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): vertex neighbors inconsistent (tot_vneighbors %d != tot_facetvertices %d).  Maybe duplicate or missing vertex\n"), Int32(totvneighbors), Int32(totfacetvertices))
                waserror[0] = 1
                vertex = ptr(qh, QH_vertex_list)
                while vertex and ptr(vertex, VERTEX_next):
                    if flag(vertex, VERTEX_deleted_BIT):
                        vertex = ptr(vertex, VERTEX_next)
                        continue
                    set_u32(qh, QH_visit_id, u32(qh, QH_visit_id) + 1)
                    var np = first_(ptr(vertex, VERTEX_neighbors))
                    while np and load[UInt64](np):
                        var neighbor = load[UInt64](np)
                        np += 8
                        if u32(neighbor, FACET_visitid) == u32(qh, QH_visit_id):
                            fprintf(qh, 6275, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): facet f%d occurs twice in neighbors of vertex v%d\n"), Int32(facet_id(neighbor)), Int32(vertex_id(vertex)))
                            errorfacet2 = errorfacet
                            errorfacet = neighbor
                        set_u32(neighbor, FACET_visitid, u32(qh, QH_visit_id))
                        if set_in(ptr(neighbor, FACET_vertices), vertex) == 0:
                            fprintf(qh, 6276, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): facet f%d is a neighbor of vertex v%d but v%d is not a vertex of f%d\n"), Int32(facet_id(neighbor)), Int32(vertex_id(vertex)), Int32(vertex_id(vertex)), Int32(facet_id(neighbor)))
                            errorfacet2 = errorfacet
                            errorfacet = neighbor
                    vertex = ptr(vertex, VERTEX_next)
                facet = facetlist
                while facet and ptr(facet, FACET_next):
                    if not flag(facet, FACET_visible_BIT):
                        var vp = first_(ptr(facet, FACET_vertices))
                        while vp and load[UInt64](vp):
                            vertex = load[UInt64](vp)
                            vp += 8
                            if set_in(ptr(vertex, VERTEX_neighbors), facet) == 0:
                                fprintf(qh, 6277, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): v%d is a vertex of facet f%d but f%d is not a neighbor of v%d\n"), Int32(vertex_id(vertex)), Int32(facet_id(facet)), Int32(facet_id(facet)), Int32(vertex_id(vertex)))
                                errorfacet2 = errorfacet
                                errorfacet = facet
                    facet = ptr(facet, FACET_next)
        var expected = i32(qh, QH_num_vertices) - set_size(qh, ptr(qh, QH_del_vertices))
        if numvertices != expected:
            fprintf(qh, 6142, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): actual number of vertices is %d, cumulative vertex count is %d\n"), Int32(numvertices), Int32(expected))
            waserror[0] = 1
        if i32(qh, QH_hull_dim) == 2 and numvertices != numfacets:
            fprintf(qh, 6143, cptr(ferr(qh)), cformat("qhull internal error (qh_checkpolygon): #vertices %d != #facets %d\n"), Int32(numvertices), Int32(numfacets))
            waserror[0] = 1
        if i32(qh, QH_hull_dim) == 3 and numvertices + numfacets - numridges // 2 != 2:
            fprintf(qh, 7063, cptr(ferr(qh)), cformat("qhull warning: #vertices %d + #facets %d - #edges %d != 2.  A vertex appears twice in a edge list.  May occur during merging.\n"), Int32(numvertices), Int32(numfacets), Int32(numridges // 2))
    if waserror[0]:
        errexit2(qh, qh_ERRqhull, errorfacet, errorfacet2)

def checkvertex(qh: UInt64, vertex: UInt64, allchecks: UInt32, waserrorp_out: BoolOut) raises QhullFailure:
    """qh_checkvertex: checks vertex (point, id, visitid and, if allchecks, its neighbors); sets *waserrorp on an
    error."""
    var waserrorp = out_addr(waserrorp_out)
    var waserror = False
    var errfacet = UInt64(0)
    if point_id(qh, ptr(vertex, VERTEX_point)) == qh_IDunknown:
        fprintf(qh, 6144, cptr(ferr(qh)), cformat("qhull internal error (qh_checkvertex): unknown point id %p\n"), cptr(ptr(vertex, VERTEX_point)))
        waserror = True
    if u32(vertex, VERTEX_id) >= u32(qh, QH_vertex_id):
        fprintf(qh, 6145, cptr(ferr(qh)), cformat("qhull internal error (qh_checkvertex): unknown vertex id v%d >= qh.vertex_id (%d)\n"), Int32(vertex_id(vertex)), Int32(u32(qh, QH_vertex_id)))
        waserror = True
    if u32(vertex, VERTEX_visitid) > u32(qh, QH_vertex_visit):
        fprintf(qh, 6413, cptr(ferr(qh)), cformat("qhull internal error (qh_checkvertex): expecting v%d.visitid <= qh.vertex_visit (%d).  Got visitid %d\n"), Int32(vertex_id(vertex)), Int32(u32(qh, QH_vertex_visit)), Int32(u32(vertex, VERTEX_visitid)))
        waserror = True
    if allchecks and not waserror and not flag(vertex, VERTEX_deleted_BIT):
        if set_size(qh, ptr(vertex, VERTEX_neighbors)):
            var np = first_(ptr(vertex, VERTEX_neighbors))
            while np and load[UInt64](np):
                var neighbor = load[UInt64](np)
                np += 8
                if set_in(ptr(neighbor, FACET_vertices), vertex) == 0:
                    fprintf(qh, 6146, cptr(ferr(qh)), cformat("qhull internal error (qh_checkvertex): neighbor f%d does not contain v%d\n"), Int32(facet_id(neighbor)), Int32(vertex_id(vertex)))
                    errfacet = neighbor
                    waserror = True
    if waserror:
        errprint(qh, cstr("ERRONEOUS"), 0, 0, 0, vertex)
        if errfacet:
            errexit(qh, qh_ERRqhull, errfacet, 0)
        store[UInt32](waserrorp, 1)

def clearcenters(qh: UInt64, type: Int32) raises QhullFailure:
    """qh_clearcenters: frees the old facet centers and sets qh.CENTERtype; a nop for the same type."""
    if i32(qh, QH_CENTERtype) != type:
        var facet = ptr(qh, QH_facet_list)
        while facet and ptr(facet, FACET_next):
            if flag(facet, FACET_tricoplanar_BIT) and not flag(facet, FACET_keepcentrum_BIT):
                set_ptr(facet, FACET_center, 0)
            elif i32(qh, QH_CENTERtype) == AS_VORONOI:
                if ptr(facet, FACET_center):
                    mem_free(qh, ptr(facet, FACET_center), i32(qh, QH_center_size))
                    set_ptr(facet, FACET_center, 0)
            else:
                if ptr(facet, FACET_center):
                    mem_free(qh, ptr(facet, FACET_center), i32(qh, QH_normal_size))
                    set_ptr(facet, FACET_center, 0)
            facet = ptr(facet, FACET_next)
        set_i32(qh, QH_CENTERtype, type)
    if tracing(qh, 2):
        fprintf(qh, 2043, cptr(ferr(qh)), cformat("qh_clearcenters: switched to center type %d\n"), Int32(type))

def createsimplex(qh: UInt64, vertices: UInt64) raises QhullFailure:
    """qh_createsimplex: makes qh.facet_list the simplex of vertices (one new facet per vertex)."""
    var toporient = True
    var newfacets = Array[UInt64, 1](fill=set_temp(qh, i32(qh, QH_hull_dim) + 1))
    var vertex_n = set_size(qh, vertices)
    var vertex_i: Int32 = 0
    while vertex_i < vertex_n:
        var vertex = elem(vertices, vertex_i)
        var nf = newfacet(qh)
        set_ptr(nf, FACET_vertices, set_new_delnthsorted(qh, vertices, vertex_n, vertex_i, 0))
        if toporient:
            set_flag(nf, FACET_toporient_BIT, True)
        appendfacet(qh, nf)
        set_flag(nf, FACET_newfacet_BIT, True)
        appendvertex(qh, vertex)
        set_append(qh, out_ptr(newfacets), nf)
        toporient = not toporient
        vertex_i += 1
    var nf = ptr(qh, QH_newfacet_list)
    while nf and ptr(nf, FACET_next):
        var nth: Int32 = 0
        var facet = ptr(qh, QH_newfacet_list)
        while facet and ptr(facet, FACET_next):
            if facet != nf:
                store[UInt64](elem_addr(ptr(nf, FACET_neighbors), nth), facet)
                nth += 1
            facet = ptr(facet, FACET_next)
        set_truncate(qh, ptr(nf, FACET_neighbors), i32(qh, QH_hull_dim))
        nf = ptr(nf, FACET_next)
    set_tempfree(qh, out_ptr(newfacets))
    if tracing(qh, 1):
        fprintf(qh, 1028, cptr(ferr(qh)), cformat("qh_createsimplex: created simplex\n"))

def facet3vertex(qh: UInt64, facet: UInt64) raises QhullFailure -> UInt64:
    """qh_facet3vertex: a temporary set of the vertices of a 3-d facet in qh_ORIENTclock order."""
    var cntprojected: Int32 = 0
    var cntvertices = set_size(qh, ptr(facet, FACET_vertices))
    var vertices = Array[UInt64, 1](fill=set_temp(qh, cntvertices))
    if flag(facet, FACET_simplicial_BIT):
        if cntvertices != 3:
            fprintf(qh, 6147, cptr(ferr(qh)), cformat("qhull internal error (qh_facet3vertex): only %d vertices for simplicial facet f%d\n"), Int32(cntvertices), Int32(facet_id(facet)))
            errexit(qh, qh_ERRqhull, facet, 0)
        var fvertices = ptr(facet, FACET_vertices)
        set_append(qh, out_ptr(vertices), elem(fvertices, 0))
        if flag(facet, FACET_toporient_BIT) != ORIENT_CLOCK:
            set_append(qh, out_ptr(vertices), elem(fvertices, 1))
        else:
            set_addnth(qh, out_ptr(vertices), 0, elem(fvertices, 1))
        set_append(qh, out_ptr(vertices), elem(fvertices, 2))
    else:
        var vertex = Array[UInt64, 1](fill=0)
        var firstridge = elem(ptr(facet, FACET_ridges), 0)
        var ridge = firstridge
        while True:
            ridge = nextridge3d(ridge, facet, out_ptr(vertex))
            if not ridge:
                break
            set_append(qh, out_ptr(vertices), vertex[0])
            cntprojected += 1
            if cntprojected > cntvertices or ridge == firstridge:
                break
        if not ridge or cntprojected != cntvertices:
            fprintf(qh, 6148, cptr(ferr(qh)), cformat("qhull internal error (qh_facet3vertex): ridges for facet %d don't match up.  got at least %d\n"), Int32(facet_id(facet)), Int32(cntprojected))
            errexit(qh, qh_ERRqhull, facet, ridge)
    return vertices[0]

def findbestfacet(qh: UInt64, point: UInt64, bestoutside: UInt32, bestdist_out: RealOut,
                  isoutside_out: BoolOut) raises QhullFailure -> UInt64:
    """qh_findbestfacet: the best facet for point, searching all facets if findbest's facet is below it."""
    var bestdist = out_addr(bestdist_out)
    var isoutside = out_addr(isoutside_out)
    var numpart = Array[Int32, 1](fill=0)
    var totpart = Array[Int32, 1](fill=0)
    var bestfacet = findbest(qh, point, ptr(qh, QH_facet_list), bestoutside, 0, bestoutside, bestdist_out,
                             isoutside_out, out_ptr(totpart))
    if load[Float64](bestdist) < -f64(qh, QH_DISTround):
        bestfacet = findfacet_all(qh, point, 0, bestdist_out, isoutside_out, out_ptr(numpart))
        totpart[0] += numpart[0]
        if (isoutside and load[UInt32](isoutside) != 0 and bestoutside != 0) or (
            isoutside and load[UInt32](isoutside) == 0 and flag(bestfacet, FACET_upperdelaunay_BIT)
        ):
            bestfacet = findbest(qh, point, bestfacet, bestoutside, 0, bestoutside, bestdist_out, isoutside_out,
                                 out_ptr(totpart))
            totpart[0] += numpart[0]
    if tracing(qh, 3):
        fprintf(qh, 3014, cptr(ferr(qh)), cformat("qh_findbestfacet: f%d dist %2.2g isoutside %d totpart %d\n"), Int32(facet_id(bestfacet)), Float64(load[Float64](bestdist)), Int32(load[UInt32](isoutside) if isoutside else UINT_MAX), Int32(totpart[0]))
    return bestfacet

def findgood(qh: UInt64, facetlist: UInt64, goodhorizon: Int32) raises QhullFailure -> Int32:
    """qh_findgood: marks the good facets of facetlist (good vertex, good point, thresholds); returns their
    number."""
    var bestfacet = UInt64(0)
    var angle = Array[Float64, 1](fill=0)
    var bestangle = REALmax
    var dist: Float64 = 0
    var numgood: Int32 = 0
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        if flag(facet, FACET_good_BIT):
            numgood += 1
        facet = ptr(facet, FACET_next)
    if i32(qh, QH_GOODvertex) > 0 and not is_true(qh, QH_MERGING):
        facet = facetlist
        while facet and ptr(facet, FACET_next):
            if flag(facet, FACET_good_BIT) and not isvertex(ptr(qh, QH_GOODvertexp), ptr(facet, FACET_vertices)):
                set_flag(facet, FACET_good_BIT, False)
                numgood -= 1
            facet = ptr(facet, FACET_next)
    if i32(qh, QH_GOODpoint) and numgood:
        facet = facetlist
        while facet and ptr(facet, FACET_next):
            if flag(facet, FACET_good_BIT) and ptr(facet, FACET_normal):
                zinc_(qh, Zdistgood)
                dist = distplane_value(qh, ptr(qh, QH_GOODpointp), facet)
                if (i32(qh, QH_GOODpoint) > 0) != (dist > 0.0):
                    set_flag(facet, FACET_good_BIT, False)
                    numgood -= 1
            facet = ptr(facet, FACET_next)
    if is_true(qh, QH_GOODthreshold) and (numgood or goodhorizon or ptr(qh, QH_GOODclosest)):
        facet = facetlist
        while facet and ptr(facet, FACET_next):
            if flag(facet, FACET_good_BIT) and ptr(facet, FACET_normal):
                if not inthresholds(qh, ptr(facet, FACET_normal), out_ptr(angle)):
                    set_flag(facet, FACET_good_BIT, False)
                    numgood -= 1
                    if angle[0] < bestangle:
                        bestangle = angle[0]
                        bestfacet = facet
            facet = ptr(facet, FACET_next)
        if numgood == 0 and (goodhorizon == 0 or ptr(qh, QH_GOODclosest)):
            var closest = ptr(qh, QH_GOODclosest)
            if closest:
                if flag(closest, FACET_visible_BIT):
                    set_ptr(qh, QH_GOODclosest, 0)
                else:
                    _ = inthresholds(qh, ptr(closest, FACET_normal), out_ptr(angle))
                    if angle[0] < bestangle:
                        bestfacet = closest
            if bestfacet and bestfacet != ptr(qh, QH_GOODclosest):
                if ptr(qh, QH_GOODclosest):
                    set_flag(ptr(qh, QH_GOODclosest), FACET_good_BIT, False)
                set_ptr(qh, QH_GOODclosest, bestfacet)
                set_flag(bestfacet, FACET_good_BIT, True)
                numgood += 1
                if tracing(qh, 2):
                    fprintf(qh, 2044, cptr(ferr(qh)), cformat("qh_findgood: f%d is closest(%2.2g) to thresholds\n"), Int32(facet_id(bestfacet)), Float64(bestangle))
                return numgood
        elif ptr(qh, QH_GOODclosest):
            set_flag(ptr(qh, QH_GOODclosest), FACET_good_BIT, False)
            set_ptr(qh, QH_GOODclosest, 0)
    zadd_(qh, Zgoodfacet, numgood)
    if tracing(qh, 2):
        fprintf(qh, 2045, cptr(ferr(qh)), cformat("qh_findgood: found %d good facets with %d good horizon and qh.GOODclosest f%d\n"), Int32(numgood), Int32(goodhorizon), Int32(getid_(ptr(qh, QH_GOODclosest))))
    if not numgood and i32(qh, QH_GOODvertex) > 0 and not is_true(qh, QH_MERGING):
        return goodhorizon
    return numgood

def findgood_all(qh: UInt64, facetlist: UInt64) raises QhullFailure:
    """qh_findgood_all: applies the good-facet tests to all facets of facetlist and sets qh.num_good."""
    var bestfacet = UInt64(0)
    var angle = Array[Float64, 1](fill=0)
    var bestangle = REALmax
    var numgood: Int32 = 0
    if (not i32(qh, QH_GOODvertex) and not is_true(qh, QH_GOODthreshold) and not i32(qh, QH_GOODpoint)
            and not is_true(qh, QH_SPLITthresholds)):
        return
    if not is_true(qh, QH_ONLYgood):
        _ = findgood(qh, ptr(qh, QH_facet_list), 0)
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        if flag(facet, FACET_good_BIT):
            numgood += 1
        facet = ptr(facet, FACET_next)
    var goodvertex = i32(qh, QH_GOODvertex)
    if goodvertex < 0 or (goodvertex > 0 and is_true(qh, QH_MERGING)):
        facet = facetlist
        while facet and ptr(facet, FACET_next):
            if flag(facet, FACET_good_BIT) and (
                (goodvertex > 0) != (isvertex(ptr(qh, QH_GOODvertexp), ptr(facet, FACET_vertices)) != 0)
            ):
                numgood -= 1
                if not numgood:
                    if is_true(qh, QH_ONLYgood):
                        fprintf(qh, 7064, cptr(ferr(qh)), cformat("qhull warning: good vertex p%d does not match last good facet f%d.  Ignored.\n"), Int32(pointid(qh, ptr(qh, QH_GOODvertexp))), Int32(facet_id(facet)))
                        return
                    elif goodvertex > 0:
                        fprintf(qh, 7065, cptr(ferr(qh)), cformat("qhull warning: point p%d is not a vertex('QV%d').\n"), Int32(goodvertex - 1), Int32(goodvertex - 1))
                    else:
                        fprintf(qh, 7066, cptr(ferr(qh)), cformat("qhull warning: point p%d is a vertex for every facet('QV-%d').\n"), Int32(-goodvertex - 1), Int32(-goodvertex - 1))
                set_flag(facet, FACET_good_BIT, False)
            facet = ptr(facet, FACET_next)
    var startgood = numgood
    if is_true(qh, QH_SPLITthresholds):
        facet = facetlist
        while facet and ptr(facet, FACET_next):
            if flag(facet, FACET_good_BIT):
                if not inthresholds(qh, ptr(facet, FACET_normal), out_ptr(angle)):
                    set_flag(facet, FACET_good_BIT, False)
                    numgood -= 1
                    if angle[0] < bestangle:
                        bestangle = angle[0]
                        bestfacet = facet
            facet = ptr(facet, FACET_next)
        if not numgood and bestfacet:
            set_flag(bestfacet, FACET_good_BIT, True)
            numgood += 1
            if i32(qh, QH_IStracing) != 0:  # trace0
                fprintf(qh, 23, cptr(ferr(qh)), cformat("qh_findgood_all: f%d is closest(%2.2g) to split thresholds\n"), Int32(facet_id(bestfacet)), Float64(bestangle))
            return
    var closest = ptr(qh, QH_GOODclosest)
    if numgood == 1 and not is_true(qh, QH_PRINTgood) and closest and flag(closest, FACET_good_BIT):
        if tracing(qh, 2):
            fprintf(qh, 2109, cptr(ferr(qh)), cformat("qh_findgood_all: undo selection of qh.GOODclosest f%d since it would fail qh_inthresholds in qh_skipfacet\n"), Int32(facet_id(closest)))
        set_flag(closest, FACET_good_BIT, False)
        numgood = 0
    set_i32(qh, QH_num_good, numgood)
    if i32(qh, QH_IStracing) != 0:  # trace0
        fprintf(qh, 24, cptr(ferr(qh)), cformat("qh_findgood_all: %d good facets remain out of %d facets\n"), Int32(numgood), Int32(startgood))

def furthestnext(qh: UInt64) raises QhullFailure:
    """qh_furthestnext: makes the facet with the furthest outside point qh.facet_next."""
    var bestfacet = UInt64(0)
    var bestdist = -REALmax
    var facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        if ptr(facet, FACET_outsideset):
            var dist = f64(facet, FACET_furthestdist)
            if dist > bestdist:
                bestfacet = facet
                bestdist = dist
        facet = ptr(facet, FACET_next)
    if bestfacet:
        removefacet(qh, bestfacet)
        prependfacet(qh, bestfacet, out_at[UInt64](qh + UInt64(QH_facet_next)))
        if tracing(qh, 1):
            fprintf(qh, 1029, cptr(ferr(qh)), cformat("qh_furthestnext: made f%d next facet(dist %.2g)\n"), Int32(facet_id(bestfacet)), Float64(bestdist))

def furthestout(qh: UInt64, facet: UInt64) raises QhullFailure:
    """qh_furthestout: makes the furthest outside point the last point of facet's outsideset.

    As in C, the set calls take the iterator's final value (NULL), not bestpoint."""
    var point = UInt64(0)
    var bestpoint = UInt64(0)
    var dist: Float64 = 0
    var bestdist = -REALmax
    var pp = first_(ptr(facet, FACET_outsideset))
    while pp:
        point = load[UInt64](pp)
        pp += 8
        if not point:
            break
        dist = distplane_value(qh, point, facet)
        zinc_(qh, Zcomputefurthest)
        if dist > bestdist:
            bestpoint = point
            bestdist = dist
    if bestpoint:
        _ = set_del(ptr(facet, FACET_outsideset), point)
        set_append(qh, out_at[UInt64](facet + UInt64(FACET_outsideset)), point)
        set_f64(facet, FACET_furthestdist, bestdist)
    set_flag(facet, FACET_notfurthest_BIT, False)
    if tracing(qh, 3):
        fprintf(qh, 3017, cptr(ferr(qh)), cformat("qh_furthestout: p%d is furthest outside point of f%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)))

def infiniteloop(qh: UInt64, facet: UInt64) raises QhullFailure:
    """qh_infiniteloop: errexit for a potential infinite loop."""
    fprintf(qh, 6149, cptr(ferr(qh)), cformat("qhull internal error (qh_infiniteloop): potential infinite loop detected.  If visible, f.replace. If newfacet, f.samecycle\n"))
    errexit(qh, qh_ERRqhull, facet, 0)

def initbuild(qh: UInt64) raises QhullFailure:
    """qh_initbuild: initial simplex, partitioned points and the first facet_next."""
    var dist = Array[Float64, 1](fill=0)
    var isoutside = Array[UInt32, 1](fill=0)
    var numpart = Array[Int32, 1](fill=0)
    if is_true(qh, QH_PRINTstatistics):
        fprintf(qh, 9350, cptr(ferr(qh)), cformat("qhull %s Statistics: %s | %s\n"), cformat(VERSION), cptr(qh + UInt64(QH_rbox_command)), cptr(qh + UInt64(QH_qhull_command)))
        _ = external_call["fflush", Int32](UInt64(0))
    set_i32(qh, QH_furthest_id, qh_IDunknown)
    set_i32(qh, QH_lastreport, 0)
    set_i32(qh, QH_lastfacets, 0)
    set_i32(qh, QH_lastmerges, 0)
    set_i32(qh, QH_lastplanes, 0)
    set_i32(qh, QH_lastdist, 0)
    set_u32(qh, QH_ridge_id, 0)
    set_u32(qh, QH_vertex_id, 0)
    set_u32(qh, QH_facet_id, 0)
    set_u32(qh, QH_vertex_visit, 0)
    set_u32(qh, QH_visit_id, 0)
    set_u32(qh, QH_maxoutdone, 0)
    var goodpoint = i32(qh, QH_GOODpoint)
    if goodpoint > 0:
        set_ptr(qh, QH_GOODpointp, point_(qh, goodpoint - 1))
    elif goodpoint < 0:
        set_ptr(qh, QH_GOODpointp, point_(qh, -goodpoint - 1))
    var goodvertex = i32(qh, QH_GOODvertex)
    if goodvertex > 0:
        set_ptr(qh, QH_GOODvertexp, point_(qh, goodvertex - 1))
    elif goodvertex < 0:
        set_ptr(qh, QH_GOODvertexp, point_(qh, -goodvertex - 1))
    var first_point = ptr(qh, QH_first_point)
    if (
        goodpoint != 0
        and (ptr(qh, QH_GOODpointp) < first_point
             or ptr(qh, QH_GOODpointp) > point_(qh, i32(qh, QH_num_points) - 1))
    ) or (
        goodvertex != 0
        and (ptr(qh, QH_GOODvertexp) < first_point
             or ptr(qh, QH_GOODvertexp) > point_(qh, i32(qh, QH_num_points) - 1))
    ):
        fprintf(qh, 6150, cptr(ferr(qh)), cformat("qhull input error: either QGn or QVn point is > p%d\n"), Int32(i32(qh, QH_num_points) - 1))
        errexit(qh, qh_ERRinput, 0, 0)
    var maxpoints = Array[UInt64, 1](fill=maxmin(
        qh, ptr(qh, QH_first_point), i32(qh, QH_num_points), i32(qh, QH_hull_dim)))
    if is_true(qh, QH_SCALElast):
        scalelast(qh, ptr(qh, QH_first_point), i32(qh, QH_num_points), i32(qh, QH_hull_dim),
                  f64(qh, QH_MINlastcoord), f64(qh, QH_MAXlastcoord), f64(qh, QH_MAXabs_coord))
    detroundoff(qh)
    var lastk = UInt64((i32(qh, QH_hull_dim) - 1) * 8)
    if (is_true(qh, QH_DELAUNAY) and load[Float64](ptr(qh, QH_upper_threshold) + lastk) > REALmax / 2
            and load[Float64](ptr(qh, QH_lower_threshold) + lastk) < -REALmax / 2):
        var i = qh_PRINTEND - 1
        while i >= 0:
            if (i32(qh, QH_PRINTout + Int(i) * 4) == qh_PRINTgeom and i32(qh, QH_DROPdim) < 0
                    and not is_true(qh, QH_GOODthreshold) and not is_true(qh, QH_SPLITthresholds)):
                break
            i -= 1
        if i < 0:
            if is_true(qh, QH_UPPERdelaunay):
                store[Float64](ptr(qh, QH_lower_threshold) + lastk, f64(qh, QH_ANGLEround) * ZERO_DELAUNAY)
                set_u32(qh, QH_GOODthreshold, 1)
            else:
                store[Float64](ptr(qh, QH_upper_threshold) + lastk, -f64(qh, QH_ANGLEround) * ZERO_DELAUNAY)
                if not is_true(qh, QH_GOODthreshold):
                    set_u32(qh, QH_SPLITthresholds, 1)
    if tracing(qh, 4):
        fprintf(qh, 4091, cptr(ferr(qh)), cformat("qh_initbuild: create sentinels for qh.facet_tail and qh.vertex_tail\n"))
    var sentinel = newfacet(qh)
    set_ptr(qh, QH_facet_tail, sentinel)
    set_ptr(qh, QH_newfacet_list, sentinel)
    set_ptr(qh, QH_facet_list, sentinel)
    set_i32(qh, QH_num_visible, 0)
    set_i32(qh, QH_num_vertices, 0)
    set_i32(qh, QH_num_facets, 0)
    var vsentinel = newvertex(qh, 0)
    set_ptr(qh, QH_vertex_tail, vsentinel)
    set_ptr(qh, QH_newvertex_list, vsentinel)
    set_ptr(qh, QH_vertex_list, vsentinel)
    var vertices = Array[UInt64, 1](fill=initialvertices(qh, i32(qh, QH_hull_dim), maxpoints[0],
                                                          ptr(qh, QH_first_point), i32(qh, QH_num_points)))
    initialhull(qh, vertices[0])
    partitionall(qh, vertices[0], ptr(qh, QH_first_point), i32(qh, QH_num_points))
    if is_true(qh, QH_PRINToptions1st) or i32(qh, QH_TRACElevel) != 0 or i32(qh, QH_IStracing) != 0:
        if i32(qh, QH_TRACElevel) != 0 or i32(qh, QH_IStracing) != 0:
            fprintf(qh, 8103, cptr(ferr(qh)), cformat("\nTrace level T%d, IStracing %d, point TP%d, merge TM%d, dist TW%2.2g, qh.tracefacet_id %d, traceridge_id %d, tracevertex_id %d, last qh.RERUN %d, %s | %s\n"), Int32(i32(qh, QH_TRACElevel)), Int32(i32(qh, QH_IStracing)), Int32(i32(qh, QH_TRACEpoint)), Int32(i32(qh, QH_TRACEmerge)), Float64(f64(qh, QH_TRACEdist)), Int32(u32(qh, QH_tracefacet_id)), Int32(u32(qh, QH_traceridge_id)), Int32(u32(qh, QH_tracevertex_id)), Int32(i32(qh, QH_TRACElastrun)), cptr(qh + UInt64(QH_rbox_command)), cptr(qh + UInt64(QH_qhull_command)))
        fprintf(qh, 8104, cptr(ferr(qh)), cformat("Options selected for Qhull %s:\n%s\n"), cformat(VERSION), cptr(qh + UInt64(QH_qhull_options)))
    resetlists(qh, 0, qh_RESETvisible)
    set_ptr(qh, QH_facet_next, ptr(qh, QH_facet_list))
    furthestnext(qh)
    if is_true(qh, QH_PREmerge):
        set_f64(qh, QH_cos_max, f64(qh, QH_premerge_cos))
        set_f64(qh, QH_centrum_radius, f64(qh, QH_premerge_centrum))
    if is_true(qh, QH_ONLYgood):
        if i32(qh, QH_GOODvertex) > 0 and is_true(qh, QH_MERGING):
            fprintf(qh, 6151, cptr(ferr(qh)), cformat("qhull input error: 'Qg QVn' (only good vertex) does not work with merging.\nUse 'QJ' to joggle the input or 'Q0' to turn off merging.\n"))
            errexit(qh, qh_ERRinput, 0, 0)
        if not (is_true(qh, QH_GOODthreshold) or i32(qh, QH_GOODpoint) != 0
                or (not is_true(qh, QH_MERGEexact) and not is_true(qh, QH_PREmerge) and ptr(qh, QH_GOODvertexp))):
            fprintf(qh, 6152, cptr(ferr(qh)), cformat("qhull input error: 'Qg' (ONLYgood) needs a good threshold('Pd0D0'), a good point(QGn or QG-n), or a good vertex with 'QJ' or 'Q0' (QVn).\n"))
            errexit(qh, qh_ERRinput, 0, 0)
        if (i32(qh, QH_GOODvertex) > 0 and not is_true(qh, QH_MERGING)
                and not isvertex(ptr(qh, QH_GOODvertexp), vertices[0])):
            var facet = findbestnew(qh, ptr(qh, QH_GOODvertexp), ptr(qh, QH_facet_list), out_ptr(dist), 0,
                                    out_ptr(isoutside), out_ptr(numpart))
            zadd_(qh, Zdistgood, numpart[0])
            if isoutside[0] == 0:
                fprintf(qh, 6153, cptr(ferr(qh)), cformat("qhull input error: point for QV%d is inside initial simplex.  It can not be made a vertex.\n"), Int32(pointid(qh, ptr(qh, QH_GOODvertexp))))
                errexit(qh, qh_ERRinput, 0, 0)
            if not addpoint(qh, ptr(qh, QH_GOODvertexp), facet, False):
                set_tempfree(qh, out_ptr(vertices))
                set_tempfree(qh, out_ptr(maxpoints))
                return
        _ = findgood(qh, ptr(qh, QH_facet_list), 0)
    set_tempfree(qh, out_ptr(vertices))
    set_tempfree(qh, out_ptr(maxpoints))
    if tracing(qh, 1):
        fprintf(qh, 1030, cptr(ferr(qh)), cformat("qh_initbuild: initial hull created and points partitioned\n"))

def initialhull(qh: UInt64, vertices: UInt64) raises QhullFailure:
    """qh_initialhull: the initial simplex from vertices, oriented outward."""
    var dist: Float64
    var minangle = REALmax
    createsimplex(qh, vertices)
    resetlists(qh, 0, qh_RESETvisible)
    set_ptr(qh, QH_facet_next, ptr(qh, QH_facet_list))
    set_ptr(qh, QH_interior_point, getcenter(qh, vertices))
    if i32(qh, QH_IStracing) != 0:
        fprintf(qh, 8105, cptr(ferr(qh)), cformat("qh_initialhull: "))
        printpoint(qh, ferr(qh), cstr("qh.interior_point"), ptr(qh, QH_interior_point))
    var firstfacet = ptr(qh, QH_facet_list)
    setfacetplane(qh, firstfacet)
    if flag(firstfacet, FACET_flipped_BIT):
        if tracing(qh, 1):
            fprintf(qh, 1065, cptr(ferr(qh)), cformat("qh_initialhull: ignore f%d flipped.  Test qh.interior_point (p-2) for clearly flipped\n"), Int32(facet_id(firstfacet)))
        set_flag(firstfacet, FACET_flipped_BIT, False)
    zinc_(qh, Zdistcheck)
    dist = distplane_value(qh, ptr(qh, QH_interior_point), firstfacet)
    var facet: UInt64
    if dist > f64(qh, QH_DISTround):
        if tracing(qh, 1):
            fprintf(qh, 1060, cptr(ferr(qh)), cformat("qh_initialhull: initial orientation incorrect, qh.interior_point is %2.2g from f%d.  Reversing orientation of all facets\n"), Float64(dist), Int32(facet_id(firstfacet)))
        facet = ptr(qh, QH_facet_list)
        while facet and ptr(facet, FACET_next):
            set_flag(facet, FACET_toporient_BIT, not flag(facet, FACET_toporient_BIT))
            facet = ptr(facet, FACET_next)
        setfacetplane(qh, firstfacet)
    facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        if facet != firstfacet:
            setfacetplane(qh, facet)
        facet = ptr(facet, FACET_next)
    facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        if flag(facet, FACET_flipped_BIT):
            if tracing(qh, 1):
                fprintf(qh, 1066, cptr(ferr(qh)), cformat("qh_initialhull: ignore f%d flipped.  Test qh.interior_point (p-2) for clearly flipped\n"), Int32(facet_id(facet)))
            set_flag(facet, FACET_flipped_BIT, False)
        zinc_(qh, Zdistcheck)
        dist = distplane_value(qh, ptr(qh, QH_interior_point), facet)
        if dist > f64(qh, QH_DISTround):
            if tracing(qh, 1):
                fprintf(qh, 1031, cptr(ferr(qh)), cformat("qh_initialhull: initial orientation incorrect, qh.interior_point is %2.2g from f%d.  Either axis-parallel facet or coplanar firstfacet f%d.  Force outside orientation of all facets\n"), Float64(dist), Int32(facet_id(facet)), Int32(facet_id(firstfacet)))
            facet = ptr(qh, QH_facet_list)
            while facet and ptr(facet, FACET_next):
                set_flag(facet, FACET_flipped_BIT, False)
                set_flag(facet, FACET_toporient_BIT, not flag(facet, FACET_toporient_BIT))
                _ = orientoutside(qh, facet)
                facet = ptr(facet, FACET_next)
            break
        facet = ptr(facet, FACET_next)
    facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        if checkflipped(qh, facet, out_at[Float64](0), ALL) == 0:
            if is_true(qh, QH_DELAUNAY) and not is_true(qh, QH_ATinfinity):
                joggle_restart(qh, "initial Delaunay cocircular or cospherical")
                if is_true(qh, QH_UPPERdelaunay):
                    fprintf(qh, 6240, cptr(ferr(qh)), cformat("Qhull precision error: initial Delaunay input sites are cocircular or cospherical.  Option 'Qs' searches all points.  Use option 'QJ' to joggle the input, otherwise cannot compute the upper Delaunay triangulation or upper Voronoi diagram of cocircular/cospherical points.\n"))
                else:
                    fprintf(qh, 6239, cptr(ferr(qh)), cformat("Qhull precision error: initial Delaunay input sites are cocircular or cospherical.  Use option 'Qz' for the Delaunay triangulation or Voronoi diagram of cocircular/cospherical points; it adds a point \"at infinity\".  Alternatively use option 'QJ' to joggle the input.  Use option 'Qs' to search all points for the initial simplex.\n"))
                printvertexlist(
                    qh, ferr(qh), cstr("\ninput sites with last coordinate projected to a paraboloid\n"),
                    ptr(qh, QH_facet_list), UInt64(0), ALL)
                errexit(qh, qh_ERRinput, 0, 0)
            else:
                joggle_restart(qh, "initial simplex is flat")
                fprintf(qh, 6154, cptr(ferr(qh)), cformat("Qhull precision error: Initial simplex is flat (facet %d is coplanar with the interior point)\n"), Int32(facet_id(facet)))
                errexit(qh, qh_ERRsingular, 0, 0)
        var np = first_(ptr(facet, FACET_neighbors))
        while np and load[UInt64](np):
            var neighbor = load[UInt64](np)
            np += 8
            var angle = getangle(qh, ptr(facet, FACET_normal), ptr(neighbor, FACET_normal))
            if angle < minangle:
                minangle = angle
        facet = ptr(facet, FACET_next)
    if minangle < qh_MAXnarrow and not is_true(qh, QH_NOnarrow):
        var diff = Array[Float64, 1](fill=1.0 + minangle)
        set_u32(qh, QH_NARROWhull, 1)
        option(qh, cstr("_narrow-hull"), out_at[Int32](0), out_ptr(diff))
        if minangle < qh_WARNnarrow and not is_true(qh, QH_RERUN) and is_true(qh, QH_PRINTprecision):
            printhelp_narrowhull(qh, ferr(qh), minangle)
    set_zval(qh, Zprocessed, i32(qh, QH_hull_dim) + 1)
    checkpolygon(qh, ptr(qh, QH_facet_list))
    checkconvex(qh, ptr(qh, QH_facet_list), DATAfault)
    if i32(qh, QH_IStracing) >= 1:
        fprintf(qh, 8105, cptr(ferr(qh)), cformat("qh_initialhull: simplex constructed\n"))

def initialvertices(qh: UInt64, dim: Int32, maxpoints: UInt64, points: UInt64, numpoints: Int32) raises QhullFailure -> UInt64:
    """qh_initialvertices: a temporary set of dim+1 vertices of a maximal simplex, in descending order."""
    var nearzero = Array[UInt32, 1](fill=0)
    var vertices = Array[UInt64, 1](fill=set_temp(qh, dim + 1))
    var simplex = Array[UInt64, 1](fill=set_temp(qh, dim + 1))
    if is_true(qh, QH_ALLpoints):
        maxsimplex(qh, dim, UInt64(0), points, numpoints, out_ptr(simplex))
    elif is_true(qh, QH_RANDOMoutside):
        while set_size(qh, simplex[0]) != dim + 1:
            var randr = random_int(qh)
            randr = randr / (RANDOM_MAX + 1)
            randr = floor(Float64(i32(qh, QH_num_points)) * randr)
            var idx = Int32(randr)
            while set_in(simplex[0], point_(qh, idx)) != 0:
                idx += 1
                idx = idx if idx < i32(qh, QH_num_points) else 0
            set_append(qh, out_ptr(simplex), point_(qh, idx))
    elif i32(qh, QH_hull_dim) >= qh_INITIALmax:
        var tested = Array[UInt64, 1](fill=set_temp(qh, dim + 1))
        set_append(qh, out_ptr(simplex), elem(maxpoints, 0))
        set_append(qh, out_ptr(simplex), elem(maxpoints, 1))
        maxsimplex(qh, min(qh_INITIALsearch, dim), maxpoints, points, numpoints, out_ptr(simplex))
        var k = set_size(qh, simplex[0])
        var point_n = set_size(qh, maxpoints)
        for point_i in range(Int(point_n)):
            var pt = elem(maxpoints, Int32(point_i))
            if k >= dim:
                break
            if (point_i & 1) != 0:
                if set_in(simplex[0], pt) == 0 and set_in(tested[0], pt) == 0:
                    _ = detsimplex(qh, pt, simplex[0], k, out_ptr(nearzero))
                    if nearzero[0] != 0:
                        set_append(qh, out_ptr(tested), pt)
                    else:
                        set_append(qh, out_ptr(simplex), pt)
                        k += 1
        point_n = set_size(qh, maxpoints)
        for point_i in range(Int(point_n)):
            var pt = elem(maxpoints, Int32(point_i))
            if k >= dim:
                break
            if (point_i & 1) == 0:
                if set_in(simplex[0], pt) == 0 and set_in(tested[0], pt) == 0:
                    _ = detsimplex(qh, pt, simplex[0], k, out_ptr(nearzero))
                    if nearzero[0] != 0:
                        set_append(qh, out_ptr(tested), pt)
                    else:
                        set_append(qh, out_ptr(simplex), pt)
                        k += 1
        point_n = set_size(qh, maxpoints)
        for point_i in range(Int(point_n)):
            var pt = elem(maxpoints, Int32(point_i))
            if set_in(simplex[0], pt) != 0 or set_in(tested[0], pt) != 0:
                store[UInt64](elem_addr(maxpoints, Int32(point_i)), 0)
        set_compact(qh, maxpoints)
        var idx = Int32(0)
        while k < dim:
            var pt = point_(qh, idx)
            idx += 1
            if not pt:
                break
            if set_in(simplex[0], pt) == 0 and set_in(tested[0], pt) == 0:
                _ = detsimplex(qh, pt, simplex[0], k, out_ptr(nearzero))
                if nearzero[0] == 0:
                    set_append(qh, out_ptr(simplex), pt)
                    k += 1
        set_tempfree(qh, out_ptr(tested))
        maxsimplex(qh, dim, maxpoints, points, numpoints, out_ptr(simplex))
    else:
        maxsimplex(qh, dim, maxpoints, points, numpoints, out_ptr(simplex))
    var sp = first_(simplex[0])
    while sp and load[UInt64](sp):
        var pt = load[UInt64](sp)
        sp += 8
        set_addnth(qh, out_ptr(vertices), 0, newvertex(qh, pt))
    set_tempfree(qh, out_ptr(simplex))
    return vertices[0]

def makenewfacets(qh: UInt64, point: UInt64) raises QhullFailure -> UInt64:
    """qh_makenewfacets: new facets from point to the horizon of qh.visible_list; returns the apex."""
    var newfacet = UInt64(0)
    var newfacet2 = UInt64(0)
    var numnew = Array[Int32, 1](fill=0)
    if is_true(qh, QH_CHECKfrequently):
        checkdelridge(qh)
    set_ptr(qh, QH_newfacet_list, ptr(qh, QH_facet_tail))
    set_ptr(qh, QH_newvertex_list, ptr(qh, QH_vertex_tail))
    var apex = newvertex(qh, point)
    appendvertex(qh, apex)
    set_u32(qh, QH_visit_id, u32(qh, QH_visit_id) + 1)
    var visible = ptr(qh, QH_visible_list)
    while visible and flag(visible, FACET_visible_BIT):
        var np = first_(ptr(visible, FACET_neighbors))
        while np and load[UInt64](np):
            set_flag(load[UInt64](np), FACET_seen_BIT, False)
            np += 8
        if ptr(visible, FACET_ridges):
            set_u32(visible, FACET_visitid, u32(qh, QH_visit_id))
            newfacet2 = makenew_nonsimplicial(qh, visible, apex, out_ptr(numnew))
        if flag(visible, FACET_simplicial_BIT):
            newfacet = makenew_simplicial(qh, visible, apex, out_ptr(numnew))
        if not is_true(qh, QH_NEWtentative):
            if newfacet2:
                newfacet = newfacet2
            if newfacet:
                set_ptr(visible, FACET_f, newfacet)
            else:
                zinc_(qh, Zinsidevisible)
            if ptr(visible, FACET_ridges):
                store[UInt64](elem_addr(ptr(visible, FACET_ridges), 0), 0)
            store[UInt64](elem_addr(ptr(visible, FACET_neighbors), 0), 0)
        visible = ptr(visible, FACET_next)
    if not is_true(qh, QH_NEWtentative):
        set_u32(qh, QH_NEWfacets, 1)
    if tracing(qh, 1):
        fprintf(qh, 1032, cptr(ferr(qh)), cformat("qh_makenewfacets: created %d new facets f%d..f%d from point p%d to horizon\n"), Int32(numnew[0]), Int32(u32(qh, QH_first_newfacet)), Int32(Int64(u32(qh, QH_facet_id)) - 1), Int32(pointid(qh, point)))
    if i32(qh, QH_IStracing) >= 4:
        printfacetlist(qh, ptr(qh, QH_newfacet_list), 0, ALL)
    return apex

def isvertex(point: UInt64, vertices: UInt64) -> UInt64:
    """qh_isvertex: the vertex of vertices at point, or NULL."""
    var vp = first_(vertices)
    while vp and load[UInt64](vp):
        var vertex = load[UInt64](vp)
        vp += 8
        if ptr(vertex, VERTEX_point) == point:
            return vertex
    return 0

def matchdupridge(qh: UInt64, atfacet: UInt64, atskip: Int32, hashsize: Int32, hashcount_out: IntOut) raises QhullFailure -> Float64:
    """qh_matchdupridge: match the duplicate ridges at atfacet/atskip (the best or furthest-apart pairs)."""
    var hashcount = out_addr(hashcount_out)
    var same = Array[UInt32, 1](fill=0)
    var skip = Array[Int32, 1](fill=0)
    var low = Array[Float64, 1](fill=0)
    var high = Array[Float64, 1](fill=0)
    var isduplicate = False
    var maxmatch = UInt64(0)
    var maxmatch2 = UInt64(0)
    var goodmatch = UInt64(0)
    var goodmatch2 = UInt64(0)
    var nextskip: Int32 = 0
    var maxskip: Int32 = 0
    var maxskip2: Int32 = 0
    var goodskip: Int32 = 0
    var goodskip2: Int32 = 0
    var maxdist = -REALmax
    var maxdist2 = 0.0
    var gooddist = 0.0
    var maxgood = WIDE_DUPRIDGE * (f64(qh, QH_ONEmerge) + f64(qh, QH_DISTround))
    var hash = gethash(qh, hashsize, ptr(atfacet, FACET_vertices), i32(qh, QH_hull_dim), 1,
                       elem(ptr(atfacet, FACET_vertices), atskip))
    if tracing(qh, 2):
        fprintf(qh, 2046, cptr(ferr(qh)), cformat("qh_matchdupridge: find dupridge matches for f%d skip %d hash %d hashcount %d\n"), Int32(facet_id(atfacet)), Int32(atskip), Int32(hash), Int32(load[Int32](hashcount)))
    var scan: Int32 = 0
    for makematch in range(2):
        set_u32(qh, QH_visit_id, u32(qh, QH_visit_id) + 1)
        var newfacet = atfacet
        var newskip = atskip
        while newfacet:
            zinc_(qh, Zhashlookup)
            var nextfacet = UInt64(0)
            set_u32(newfacet, FACET_visitid, u32(qh, QH_visit_id))
            scan = hash
            while True:
                var facet = elem(ptr(qh, QH_hash_table), scan)
                if not facet:
                    break
                if flag(facet, FACET_dupridge_BIT) and u32(facet, FACET_visitid) != u32(qh, QH_visit_id):
                    zinc_(qh, Zhashtests)
                    if matchvertices(qh, 1, ptr(newfacet, FACET_vertices), newskip, ptr(facet, FACET_vertices),
                                     out_ptr(skip), out_ptr(same)) != 0:
                        if elem(ptr(newfacet, FACET_vertices), newskip) == elem(ptr(facet, FACET_vertices), skip[0]):
                            if tracing(qh, 3):
                                fprintf(qh, 3053, cptr(ferr(qh)), cformat("qh_matchdupridge: duplicate ridge due to duplicate facets (f%d skip %d and f%d skip %d) previously reported as QH7084.  Maximize dupdist to force vertex merge\n"), Int32(facet_id(newfacet)), Int32(newskip), Int32(facet_id(facet)), Int32(skip[0]))
                            isduplicate = True
                        var ismatch = same[0] == UInt32(
                            flag(newfacet, FACET_toporient_BIT) != flag(facet, FACET_toporient_BIT))
                        if elem(ptr(facet, FACET_neighbors), skip[0]) != qh_DUPLICATEridge:
                            if makematch == 0:
                                fprintf(qh, 6155, cptr(ferr(qh)), cformat("qhull topology error (qh_matchdupridge): missing qh_DUPLICATEridge at f%d skip %d for new f%d skip %d hash %d ismatch %d.  Set by qh_matchneighbor\n"), Int32(facet_id(facet)), Int32(skip[0]), Int32(facet_id(newfacet)), Int32(newskip), Int32(hash), Int32(ismatch))
                                errexit2(qh, qh_ERRtopology, facet, newfacet)
                        elif not ismatch:
                            nextfacet = facet
                            nextskip = skip[0]
                        elif elem(ptr(newfacet, FACET_neighbors), newskip) == qh_DUPLICATEridge:
                            if makematch != 0:
                                if flag(newfacet, FACET_tricoplanar_BIT):
                                    store[UInt64](elem_addr(ptr(facet, FACET_neighbors), skip[0]), newfacet)
                                    store[UInt64](elem_addr(ptr(newfacet, FACET_neighbors), newskip), facet)
                                    store[Int32](hashcount, load[Int32](hashcount) - 2)
                                    if tracing(qh, 2):
                                        fprintf(qh, 2075, cptr(ferr(qh)), cformat("qh_matchdupridge: allow tricoplanar dupridge for new f%d skip %d and f%d skip %d\n"), Int32(facet_id(newfacet)), Int32(newskip), Int32(facet_id(facet)), Int32(skip[0]))
                                elif goodmatch and goodmatch2:
                                    store[UInt64](elem_addr(ptr(goodmatch2, FACET_neighbors), goodskip2),
                                                  qh_MERGEridge)
                                    store[UInt64](elem_addr(ptr(facet, FACET_neighbors), skip[0]), newfacet)
                                    store[UInt64](elem_addr(ptr(newfacet, FACET_neighbors), newskip), facet)
                                    store[Int32](hashcount, load[Int32](hashcount) - 2)
                                    if tracing(qh, 2):
                                        fprintf(qh, 2105, cptr(ferr(qh)), cformat("qh_matchdupridge: make good forced merge of dupridge f%d skip %d into f%d skip %d, keep new f%d skip %d and f%d skip %d, dist %4.4g\n"), Int32(facet_id(goodmatch)), Int32(goodskip), Int32(facet_id(goodmatch2)), Int32(goodskip2), Int32(facet_id(newfacet)), Int32(newskip), Int32(facet_id(facet)), Int32(skip[0]), Float64(gooddist))
                                    goodmatch2 = 0
                                else:
                                    store[UInt64](elem_addr(ptr(facet, FACET_neighbors), skip[0]), newfacet)
                                    store[UInt64](elem_addr(ptr(newfacet, FACET_neighbors), newskip), qh_MERGEridge)
                                    store[Int32](hashcount, load[Int32](hashcount) - 2)
                                    if tracing(qh, 3):
                                        fprintf(qh, 3073, cptr(ferr(qh)), cformat("qh_matchdupridge: make forced merge of dupridge for new f%d skip %d and f%d skip %d, maxdist %4.4g in qh_forcedmerges\n"), Int32(facet_id(newfacet)), Int32(newskip), Int32(facet_id(facet)), Int32(skip[0]), Float64(maxdist2))
                            else:
                                if not ptr(facet, FACET_normal):
                                    setfacetplane(qh, facet)
                                if not ptr(newfacet, FACET_normal):
                                    setfacetplane(qh, newfacet)
                                var dupdist = getdistance(qh, facet, newfacet, out_ptr(low), out_ptr(high))
                                var dupdist2 = getdistance(qh, newfacet, facet, out_ptr(low), out_ptr(high))
                                var fflip = flag(facet, FACET_flipped_BIT)
                                var nflip = flag(newfacet, FACET_flipped_BIT)
                                if isduplicate:
                                    goodmatch = 0
                                    if dupdist2 < dupdist:
                                        dupdist = dupdist2
                                    maxdist = dupdist
                                    maxdist2 = REALmax / 2
                                    maxmatch = facet
                                    maxskip = skip[0]
                                    maxmatch2 = newfacet
                                    maxskip2 = newskip
                                    break
                                elif fflip and not nflip and dupdist < maxgood:
                                    if not goodmatch or not flag(goodmatch, FACET_flipped_BIT) or dupdist < gooddist:
                                        goodmatch = facet
                                        goodskip = skip[0]
                                        goodmatch2 = newfacet
                                        goodskip2 = newskip
                                        gooddist = dupdist
                                        if tracing(qh, 3):
                                            fprintf(qh, 3070, cptr(ferr(qh)), cformat("qh_matchdupridge: try good dupridge flipped f%d skip %d into new f%d skip %d at dist %2.2g otherdist %2.2g\n"), Int32(facet_id(goodmatch)), Int32(goodskip), Int32(facet_id(goodmatch2)), Int32(goodskip2), Float64(gooddist), Float64(dupdist2))
                                elif nflip and not fflip and dupdist2 < maxgood:
                                    if not goodmatch or not flag(goodmatch, FACET_flipped_BIT) or dupdist2 < gooddist:
                                        goodmatch = newfacet
                                        goodskip = newskip
                                        goodmatch2 = facet
                                        goodskip2 = skip[0]
                                        gooddist = dupdist2
                                        if tracing(qh, 3):
                                            fprintf(qh, 3071, cptr(ferr(qh)), cformat("qh_matchdupridge: try good dupridge flipped new f%d skip %d into f%d skip %d at dist %2.2g otherdist %2.2g\n"), Int32(facet_id(goodmatch)), Int32(goodskip), Int32(facet_id(goodmatch2)), Int32(goodskip2), Float64(gooddist), Float64(dupdist))
                                elif dupdist < maxgood and (not nflip or fflip):
                                    if not goodmatch or (not flag(goodmatch, FACET_flipped_BIT)
                                                         and dupdist < gooddist):
                                        goodmatch = facet
                                        goodskip = skip[0]
                                        goodmatch2 = newfacet
                                        goodskip2 = newskip
                                        gooddist = dupdist
                                        if tracing(qh, 3):
                                            fprintf(qh, 3072, cptr(ferr(qh)), cformat("qh_matchdupridge: try good dupridge f%d skip %d into new f%d skip %d at dist %2.2g otherdist %2.2g\n"), Int32(facet_id(goodmatch)), Int32(goodskip), Int32(facet_id(goodmatch2)), Int32(goodskip2), Float64(gooddist), Float64(dupdist2))
                                elif dupdist2 < maxgood and (not fflip or nflip):
                                    if not goodmatch or (not flag(goodmatch, FACET_flipped_BIT)
                                                         and dupdist2 < gooddist):
                                        goodmatch = newfacet
                                        goodskip = newskip
                                        goodmatch2 = facet
                                        goodskip2 = skip[0]
                                        gooddist = dupdist2
                                        if tracing(qh, 3):
                                            fprintf(qh, 3018, cptr(ferr(qh)), cformat("qh_matchdupridge: try good dupridge new f%d skip %d into f%d skip %d at dist %2.2g otherdist %2.2g\n"), Int32(facet_id(goodmatch)), Int32(goodskip), Int32(facet_id(goodmatch2)), Int32(goodskip2), Float64(gooddist), Float64(dupdist))
                                elif not goodmatch:
                                    if not nflip or fflip:
                                        if dupdist2 < dupdist:
                                            dupdist = dupdist2
                                    if dupdist > maxdist:
                                        maxdist2 = maxdist
                                        maxdist = dupdist
                                        maxmatch = facet
                                        maxskip = skip[0]
                                        maxmatch2 = newfacet
                                        maxskip2 = newskip
                                        if tracing(qh, 3):
                                            fprintf(qh, 3055, cptr(ferr(qh)), cformat("qh_matchdupridge: try furthest dupridge f%d skip %d new f%d skip %d at dist %2.2g\n"), Int32(facet_id(maxmatch)), Int32(maxskip), Int32(facet_id(maxmatch2)), Int32(maxskip2), Float64(maxdist))
                                    elif dupdist > maxdist2:
                                        maxdist2 = dupdist
                scan += 1
                if scan >= hashsize:
                    scan = 0
            if makematch != 0 and elem(ptr(newfacet, FACET_neighbors), newskip) == qh_DUPLICATEridge:
                fprintf(qh, 6156, cptr(ferr(qh)), cformat("qhull internal error (qh_matchdupridge): no MERGEridge match for dupridge new f%d skip %d at hash %d..%d\n"), Int32(facet_id(newfacet)), Int32(newskip), Int32(hash), Int32(scan))
                errexit(qh, qh_ERRqhull, newfacet, 0)
            newfacet = nextfacet
            newskip = nextskip
        if makematch == 0:
            if not maxmatch and not goodmatch:
                fprintf(qh, 6157, cptr(ferr(qh)), cformat("qhull internal error (qh_matchdupridge): no maximum or good match for dupridge new f%d skip %d at hash %d..%d\n"), Int32(facet_id(atfacet)), Int32(atskip), Int32(hash), Int32(scan))
                errexit(qh, qh_ERRqhull, atfacet, 0)
            if goodmatch:
                store[UInt64](elem_addr(ptr(goodmatch, FACET_neighbors), goodskip), goodmatch2)
                store[UInt64](elem_addr(ptr(goodmatch2, FACET_neighbors), goodskip2), goodmatch)
                store[Int32](hashcount, load[Int32](hashcount) - 2)
                if flag(goodmatch, FACET_flipped_BIT):
                    if not flag(goodmatch2, FACET_flipped_BIT):
                        zinc_(qh, Zflipridge)
                    else:
                        zinc_(qh, Zflipridge2)
            else:
                store[UInt64](elem_addr(ptr(maxmatch, FACET_neighbors), maxskip), maxmatch2)
                store[UInt64](elem_addr(ptr(maxmatch2, FACET_neighbors), maxskip2), maxmatch)
                store[Int32](hashcount, load[Int32](hashcount) - 2)
                zinc_(qh, Zmultiridge)
                if i32(qh, QH_IStracing) != 0:  # trace0
                    fprintf(qh, 25, cptr(ferr(qh)), cformat("qh_matchdupridge: keep dupridge f%d skip %d and f%d skip %d, dist %4.4g\n"), Int32(facet_id(maxmatch2)), Int32(maxskip2), Int32(facet_id(maxmatch)), Int32(maxskip), Float64(maxdist))
    if goodmatch:
        return gooddist
    return maxdist2

def nearcoplanar(qh: UInt64) raises QhullFailure:
    """qh_nearcoplanar: drop the coplanar points that 'Qc'/'Qi' do not keep."""
    var facet: UInt64
    if not is_true(qh, QH_KEEPcoplanar) and not is_true(qh, QH_KEEPinside):
        facet = ptr(qh, QH_facet_list)
        while facet and ptr(facet, FACET_next):
            if ptr(facet, FACET_coplanarset):
                set_free(qh, out_at[UInt64](facet + UInt64(FACET_coplanarset)))
            facet = ptr(facet, FACET_next)
    elif not is_true(qh, QH_KEEPcoplanar) or not is_true(qh, QH_KEEPinside):
        var innerplane = Array[Float64, 1](fill=0)
        var dist: Float64 = 0
        outerinner(qh, UInt64(0), out_at[Float64](0), out_ptr(innerplane))
        if f64(qh, QH_JOGGLEmax) < REALmax / 2:
            innerplane[0] -= f64(qh, QH_JOGGLEmax) * sqrt(Float64(i32(qh, QH_hull_dim)))
        var numpart: Int32 = 0
        facet = ptr(qh, QH_facet_list)
        while facet and ptr(facet, FACET_next):
            if ptr(facet, FACET_coplanarset):
                var pp = first_(ptr(facet, FACET_coplanarset))
                while pp and load[UInt64](pp):
                    var point = load[UInt64](pp)
                    numpart += 1
                    dist = distplane_value(qh, point, facet)
                    if dist < innerplane[0]:
                        if not is_true(qh, QH_KEEPinside):
                            store[UInt64](pp, 0)
                    elif not is_true(qh, QH_KEEPcoplanar):
                        store[UInt64](pp, 0)
                    pp += 8
                set_compact(qh, ptr(facet, FACET_coplanarset))
            facet = ptr(facet, FACET_next)
        zadd_(qh, Zcheckpart, numpart)

def newhashtable(qh: UInt64, newsize: Int32) raises QhullFailure -> Int32:
    """qh_newhashtable: a zeroed qh.hash_table of an odd size not divisible by 3 or 5; returns its size."""
    var size = ((newsize + 1) * HASH_FACTOR) | 1
    while True:
        if newsize < 0 or size < 0:
            fprintf(qh, 6236, cptr(ptr(qh, QHMEM_FERR)), cformat("qhull error (qh_newhashtable): negative request (%d) or size (%d).  Did int overflow due to high-D?\n"), Int32(newsize), Int32(size))
            errexit(qh, qh_ERRmem, 0, 0)
        if (size % 3) != 0 and (size % 5) != 0:
            break
        size += 2
    set_ptr(qh, QH_hash_table, set_new(qh, size))
    set_zero(qh, ptr(qh, QH_hash_table), 0, size)
    return size

def newvertex(qh: UInt64, point: UInt64) raises QhullFailure -> UInt64:
    """qh_newvertex: a new vertex at point."""
    zinc_(qh, Ztotvertices)
    var vertex = mem_alloc(qh, Int32(VERTEX_SIZE))
    zero_bytes(vertex, VERTEX_SIZE)
    if u32(qh, QH_vertex_id) == UINT_MAX:
        mem_free(qh, vertex, Int32(VERTEX_SIZE))
        fprintf(qh, 6159, cptr(ferr(qh)), cformat("qhull error: 2^32 or more vertices.  vertexT.id field overflows.  Vertices would not be sorted correctly.\n"))
        errexit(qh, qh_ERRother, 0, 0)
    if u32(qh, QH_vertex_id) == u32(qh, QH_tracevertex_id):
        set_ptr(qh, QH_tracevertex, vertex)
    var id = u32(qh, QH_vertex_id)
    set_u32(qh, QH_vertex_id, id + 1)
    set_u32(vertex, VERTEX_id, id)
    set_ptr(vertex, VERTEX_point, point)
    if tracing(qh, 4):
        fprintf(qh, 4060, cptr(ferr(qh)), cformat("qh_newvertex: vertex p%d(v%d) created\n"), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(vertex_id(vertex)))
    return vertex

def nextfacet2d(facet: UInt64, nextvertexp_out: SetOut) -> UInt64:
    """qh_nextfacet2d: the next facet and vertex of a 2-d facet in qh_ORIENTclock order."""
    var nextvertexp = out_addr(nextvertexp_out)
    var nextfacet: UInt64
    if flag(facet, FACET_toporient_BIT) != ORIENT_CLOCK:
        store[UInt64](nextvertexp, elem(ptr(facet, FACET_vertices), 0))
        nextfacet = elem(ptr(facet, FACET_neighbors), 0)
    else:
        store[UInt64](nextvertexp, elem(ptr(facet, FACET_vertices), 1))
        nextfacet = elem(ptr(facet, FACET_neighbors), 1)
    return nextfacet

def nextridge3d(atridge: UInt64, facet: UInt64, vertexp_out: SetOut) -> UInt64:
    """qh_nextridge3d: the next ridge and vertex of a 3-d facet in qh_ORIENTclock order."""
    var vertexp = out_addr(vertexp_out)
    var atvertex: UInt64
    if (ptr(atridge, RIDGE_top) == facet) != ORIENT_CLOCK:
        atvertex = elem(ptr(atridge, RIDGE_vertices), 1)
    else:
        atvertex = elem(ptr(atridge, RIDGE_vertices), 0)
    var rp = first_(ptr(facet, FACET_ridges))
    while rp and load[UInt64](rp):
        var ridge = load[UInt64](rp)
        rp += 8
        if ridge == atridge:
            continue
        var vertex: UInt64
        var othervertex: UInt64
        if (ptr(ridge, RIDGE_top) == facet) != ORIENT_CLOCK:
            othervertex = elem(ptr(ridge, RIDGE_vertices), 1)
            vertex = elem(ptr(ridge, RIDGE_vertices), 0)
        else:
            vertex = elem(ptr(ridge, RIDGE_vertices), 1)
            othervertex = elem(ptr(ridge, RIDGE_vertices), 0)
        if vertex == atvertex:
            if vertexp:
                store[UInt64](vertexp, othervertex)
            return ridge
    return 0

def opposite_vertex(qh: UInt64, facet_a: UInt64, neighbor: UInt64) raises QhullFailure -> UInt64:
    """qh_opposite_vertex: the vertex of simplicial facet_a opposite to neighbor."""
    var opposite = UInt64(0)
    if flag(facet_a, FACET_simplicial_BIT):
        var neighbors = ptr(facet_a, FACET_neighbors)
        var facet_n = set_size(qh, neighbors)
        for facet_i in range(Int(facet_n)):
            if elem(neighbors, Int32(facet_i)) == neighbor:
                opposite = elem(ptr(facet_a, FACET_vertices), Int32(facet_i))
                break
    if not opposite:
        fprintf(qh, 6396, cptr(ferr(qh)), cformat("qhull internal error (qh_opposite_vertex): opposite vertex in facet f%d to neighbor f%d is not defined.  Either is facet is not simplicial or neighbor not found\n"), Int32(facet_id(facet_a)), Int32(facet_id(neighbor)))
        errexit2(qh, qh_ERRqhull, facet_a, neighbor)
    return opposite

def outcoplanar(qh: UInt64) raises QhullFailure:
    """qh_outcoplanar: move the outside sets to the coplanar sets (qh.NARROWhull)."""
    var dist = Array[Float64, 1](fill=0)
    if tracing(qh, 1):
        fprintf(qh, 1033, cptr(ferr(qh)), cformat("qh_outcoplanar: move outsideset to coplanarset for qh->NARROWhull\n"))
    var facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        var pp = first_(ptr(facet, FACET_outsideset))
        while pp and load[UInt64](pp):
            var point = load[UInt64](pp)
            pp += 8
            set_i32(qh, QH_num_outside, i32(qh, QH_num_outside) - 1)
            if is_true(qh, QH_KEEPcoplanar) or is_true(qh, QH_KEEPnearinside):
                dist[0] = distplane_value(qh, point, facet)
                zinc_(qh, Zpartition)
                partitioncoplanar(qh, point, facet, out_addr(out_ptr(dist)), u32(qh, QH_findbestnew))
        set_free(qh, out_at[UInt64](facet + UInt64(FACET_outsideset)))
        facet = ptr(facet, FACET_next)

def point_(qh: UInt64, id_in: Int32) raises QhullFailure -> UInt64:
    """qh_point: the point with id, or NULL."""
    var id = id_in
    if id < 0:
        return 0
    if id < i32(qh, QH_num_points):
        return ptr(qh, QH_first_point) + UInt64(Int(id) * Int(i32(qh, QH_hull_dim)) * 8)
    id -= i32(qh, QH_num_points)
    if id < set_size(qh, ptr(qh, QH_other_points)):
        return elem(ptr(qh, QH_other_points), id)
    return 0

def point_add(qh: UInt64, set: UInt64, point: UInt64, elem_: UInt64) raises QhullFailure:
    """qh_point_add: set[pointid(point)] = elem_."""
    var size = return_size(set)
    var id = Int32(pointid(qh, point))
    if id < 0:
        fprintf(qh, 7067, cptr(ferr(qh)), cformat("qhull internal warning (point_add): unknown point %p id %d\n"), cptr(point), Int32(id))
    elif id >= size:
        fprintf(qh, 6160, cptr(ferr(qh)), cformat("qhull internal error (point_add): point p%d is out of bounds(%d)\n"), Int32(id), Int32(size))
        errexit(qh, qh_ERRqhull, 0, 0)
    else:
        store[UInt64](elem_addr(set, id), elem_)

def pointfacet(qh: UInt64) raises QhullFailure -> UInt64:
    """qh_pointfacet: a temporary set of the facet of each point (by point id), NULL if none."""
    var numpoints = i32(qh, QH_num_points) + set_size(qh, ptr(qh, QH_other_points))
    var facets = set_temp(qh, numpoints)
    set_zero(qh, facets, 0, numpoints)
    set_u32(qh, QH_vertex_visit, u32(qh, QH_vertex_visit) + 1)
    var facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        var vp = first_(ptr(facet, FACET_vertices))
        while vp and load[UInt64](vp):
            var vertex = load[UInt64](vp)
            vp += 8
            if u32(vertex, VERTEX_visitid) != u32(qh, QH_vertex_visit):
                set_u32(vertex, VERTEX_visitid, u32(qh, QH_vertex_visit))
                point_add(qh, facets, ptr(vertex, VERTEX_point), facet)
        var pp = first_(ptr(facet, FACET_coplanarset))
        while pp and load[UInt64](pp):
            point_add(qh, facets, load[UInt64](pp), facet)
            pp += 8
        pp = first_(ptr(facet, FACET_outsideset))
        while pp and load[UInt64](pp):
            point_add(qh, facets, load[UInt64](pp), facet)
            pp += 8
        facet = ptr(facet, FACET_next)
    return facets

def pointvertex(qh: UInt64) raises QhullFailure -> UInt64:
    """qh_pointvertex: a temporary set of the vertex of each point (by point id), NULL if none."""
    var numpoints = i32(qh, QH_num_points) + set_size(qh, ptr(qh, QH_other_points))
    var vertices = set_temp(qh, numpoints)
    set_zero(qh, vertices, 0, numpoints)
    var vertex = ptr(qh, QH_vertex_list)
    while vertex and ptr(vertex, VERTEX_next):
        point_add(qh, vertices, ptr(vertex, VERTEX_point), vertex)
        vertex = ptr(vertex, VERTEX_next)
    return vertices

def prependfacet(qh: UInt64, facet: UInt64, facetlist_out: SetOut) raises QhullFailure:
    """qh_prependfacet: link facet before *facetlist (qh.facet_tail if NULL) and make it the new *facetlist."""
    var facetlist = out_addr(facetlist_out)
    if tracing(qh, 4):
        fprintf(qh, 4061, cptr(ferr(qh)), cformat("qh_prependfacet: prepend f%d before f%d\n"), Int32(facet_id(facet)), Int32(getid_(load[UInt64](facetlist))))
    if not load[UInt64](facetlist):
        store[UInt64](facetlist, ptr(qh, QH_facet_tail))
    var list = load[UInt64](facetlist)
    var prevfacet = ptr(list, FACET_previous)
    set_ptr(facet, FACET_previous, prevfacet)
    if prevfacet:
        set_ptr(prevfacet, FACET_next, facet)
    set_ptr(list, FACET_previous, facet)
    set_ptr(facet, FACET_next, load[UInt64](facetlist))
    if ptr(qh, QH_facet_list) == list:
        set_ptr(qh, QH_facet_list, facet)
    if ptr(qh, QH_facet_next) == list:
        set_ptr(qh, QH_facet_next, facet)
    store[UInt64](facetlist, facet)
    set_i32(qh, QH_num_facets, i32(qh, QH_num_facets) + 1)

def printhashtable(qh: UInt64, fp: UInt64) raises QhullFailure:
    """qh_printhashtable: print the facets of qh.hash_table with unmatched neighbors."""
    var table = ptr(qh, QH_hash_table)
    var facet_n = set_size(qh, table)
    for facet_i in range(Int(facet_n)):
        var facet = elem(table, Int32(facet_i))
        if not facet:
            continue
        var neighbors = ptr(facet, FACET_neighbors)
        var neighbor_n = set_size(qh, neighbors)
        var neighbor_i: Int32 = 0
        while neighbor_i < neighbor_n:
            var neighbor = elem(neighbors, neighbor_i)
            if not neighbor or neighbor == qh_MERGEridge or neighbor == qh_DUPLICATEridge:
                break
            neighbor_i += 1
        if neighbor_i == neighbor_n:
            continue
        fprintf(qh, 9283, cptr(fp), cformat("hash %d f%d "), Int32(facet_i), Int32(facet_id(facet)))
        var vp = first_(ptr(facet, FACET_vertices))
        while vp and load[UInt64](vp):
            fprintf(qh, 9284, cptr(fp), cformat("v%d "), Int32(vertex_id(load[UInt64](vp))))
            vp += 8
        fprintf(qh, 9285, cptr(fp), cformat("\n neighbors:"))
        neighbors = ptr(facet, FACET_neighbors)
        neighbor_n = set_size(qh, neighbors)
        for k in range(Int(neighbor_n)):
            var neighbor = elem(neighbors, Int32(k))
            var id: Int64
            if neighbor == qh_MERGEridge:
                id = -3
            elif neighbor == qh_DUPLICATEridge:
                id = -2
            else:
                id = getid_(neighbor)
            fprintf(qh, 9286, cptr(fp), cformat(" %d"), Int32(id))
        fprintf(qh, 9287, cptr(fp), cformat("\n"))

def printlists(qh: UInt64) raises QhullFailure:
    """qh_printlists: print the facet and vertex lists."""
    var count: Int32 = 0
    fprintf(qh, 3062, cptr(ferr(qh)), cformat("qh_printlists: max_outside %2.2g all facets:"), Float64(f64(qh, QH_max_outside)))
    var facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        count += 1
        if count % 100 == 0:
            fprintf(qh, 8109, cptr(ferr(qh)), cformat("\n     "))
        fprintf(qh, 8110, cptr(ferr(qh)), cformat(" %d"), Int32(facet_id(facet)))
        facet = ptr(facet, FACET_next)
    fprintf(qh, 8111, cptr(ferr(qh)), cformat("\n  qh.visible_list f%d, newfacet_list f%d, facet_next f%d for qh_addpoint\n  qh.newvertex_list v%d all vertices:"), Int32(getid_(ptr(qh, QH_visible_list))), Int32(getid_(ptr(qh, QH_newfacet_list))), Int32(getid_(ptr(qh, QH_facet_next))), Int32(vgetid_(ptr(qh, QH_newvertex_list))))
    count = 0
    var vertex = ptr(qh, QH_vertex_list)
    while vertex and ptr(vertex, VERTEX_next):
        count += 1
        if count % 100 == 0:
            fprintf(qh, 8112, cptr(ferr(qh)), cformat("\n     "))
        fprintf(qh, 8113, cptr(ferr(qh)), cformat(" %d"), Int32(vertex_id(vertex)))
        vertex = ptr(vertex, VERTEX_next)
    fprintf(qh, 8114, cptr(ferr(qh)), cformat("\n"))

def replacefacetvertex(qh: UInt64, facet: UInt64, oldvertex: UInt64, newvertex: UInt64) raises QhullFailure:
    """qh_replacefacetvertex: replace oldvertex by newvertex in simplicial facet, keeping vertices sorted."""
    var old_i: Int32 = -1
    var new_i: Int32 = -1
    if tracing(qh, 3):
        fprintf(qh, 3038, cptr(ferr(qh)), cformat("qh_replacefacetvertex: replace v%d with v%d in f%d\n"), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)), Int32(facet_id(facet)))
    if not flag(facet, FACET_simplicial_BIT):
        fprintf(qh, 6283, cptr(ferr(qh)), cformat("qhull internal error (qh_replacefacetvertex): f%d is not simplicial\n"), Int32(facet_id(facet)))
        errexit(qh, qh_ERRqhull, facet, 0)
    var vertices = ptr(facet, FACET_vertices)
    var vertex_n = set_size(qh, vertices)
    for k in range(Int(vertex_n)):
        var vertex_i = Int32(k)
        var vertex = elem(vertices, vertex_i)
        if new_i == -1 and u32(vertex, VERTEX_id) < u32(newvertex, VERTEX_id):
            new_i = vertex_i
        elif u32(vertex, VERTEX_id) == u32(newvertex, VERTEX_id):
            fprintf(qh, 6281, cptr(ferr(qh)), cformat("qhull internal error (qh_replacefacetvertex): f%d already contains new v%d\n"), Int32(facet_id(facet)), Int32(vertex_id(newvertex)))
            errexit(qh, qh_ERRqhull, facet, 0)
        if u32(vertex, VERTEX_id) == u32(oldvertex, VERTEX_id):
            old_i = vertex_i
    if old_i == -1:
        fprintf(qh, 6282, cptr(ferr(qh)), cformat("qhull internal error (qh_replacefacetvertex): f%d does not contain old v%d\n"), Int32(facet_id(facet)), Int32(vertex_id(oldvertex)))
        errexit(qh, qh_ERRqhull, facet, 0)
    if new_i == -1:
        new_i = vertex_n
    if old_i < new_i:
        new_i -= 1
    if (old_i & 1) != (new_i & 1):
        set_flag(facet, FACET_toporient_BIT, not flag(facet, FACET_toporient_BIT))
    _ = set_delnthsorted(qh, ptr(facet, FACET_vertices), old_i)
    set_addnth(qh, out_at[UInt64](facet + UInt64(FACET_vertices)), new_i, newvertex)
    var neighbor = elem(ptr(facet, FACET_neighbors), old_i)
    _ = set_delnthsorted(qh, ptr(facet, FACET_neighbors), old_i)
    set_addnth(qh, out_at[UInt64](facet + UInt64(FACET_neighbors)), new_i, neighbor)

def resetlists(qh: UInt64, stats: UInt32, reset_visible: UInt32) raises QhullFailure:
    """qh_resetlists: clear qh.newvertex_list, qh.newfacet_list and (if reset_visible) qh.visible_list."""
    var totnew: Int32 = 0
    var totver: Int32 = 0
    if tracing(qh, 2):
        fprintf(qh, 2066, cptr(ferr(qh)), cformat("qh_resetlists: reset newvertex_list v%d, newfacet_list f%d, visible_list f%d, facet_list f%d next f%d vertex_list v%d -- NEWfacets? %d, NEWtentative? %d, stats? %d\n"), Int32(vgetid_(ptr(qh, QH_newvertex_list))), Int32(getid_(ptr(qh, QH_newfacet_list))), Int32(getid_(ptr(qh, QH_visible_list))), Int32(getid_(ptr(qh, QH_facet_list))), Int32(getid_(ptr(qh, QH_facet_next))), Int32(vgetid_(ptr(qh, QH_vertex_list))), Int32(u32(qh, QH_NEWfacets)), Int32(u32(qh, QH_NEWtentative)), Int32(stats))
    var vertex: UInt64
    var newfacet: UInt64
    if stats != 0:
        vertex = ptr(qh, QH_newvertex_list)
        while vertex and ptr(vertex, VERTEX_next):
            totver += 1
            vertex = ptr(vertex, VERTEX_next)
        newfacet = ptr(qh, QH_newfacet_list)
        while newfacet and ptr(newfacet, FACET_next):
            totnew += 1
            newfacet = ptr(newfacet, FACET_next)
        zadd_(qh, Zvisvertextot, totver)
        zmax_(qh, Zvisvertexmax, totver)
        zadd_(qh, Znewfacettot, totnew)
        zmax_(qh, Znewfacetmax, totnew)
    vertex = ptr(qh, QH_newvertex_list)
    while vertex and ptr(vertex, VERTEX_next):
        set_flag(vertex, VERTEX_newfacet_BIT, False)
        vertex = ptr(vertex, VERTEX_next)
    set_ptr(qh, QH_newvertex_list, 0)
    set_u32(qh, QH_first_newfacet, 0)
    newfacet = ptr(qh, QH_newfacet_list)
    while newfacet and ptr(newfacet, FACET_next):
        set_flag(newfacet, FACET_newfacet_BIT, False)
        set_flag(newfacet, FACET_dupridge_BIT, False)
        newfacet = ptr(newfacet, FACET_next)
    set_ptr(qh, QH_newfacet_list, 0)
    if reset_visible != 0:
        var visible = ptr(qh, QH_visible_list)
        while visible and flag(visible, FACET_visible_BIT):
            set_ptr(visible, FACET_f, 0)
            set_flag(visible, FACET_visible_BIT, False)
            visible = ptr(visible, FACET_next)
        set_i32(qh, QH_num_visible, 0)
    set_ptr(qh, QH_visible_list, 0)
    set_u32(qh, QH_NEWfacets, 0)
    set_u32(qh, QH_NEWtentative, 0)

def setvoronoi_all(qh: UInt64) raises QhullFailure:
    """qh_setvoronoi_all: the Voronoi centers of all facets."""
    clearcenters(qh, AS_VORONOI)
    vertexneighbors(qh)
    var facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        if (not ptr(facet, FACET_normal) or not flag(facet, FACET_upperdelaunay_BIT)
                or is_true(qh, QH_UPPERdelaunay)):
            if not ptr(facet, FACET_center):
                set_ptr(facet, FACET_center, facetcenter(qh, ptr(facet, FACET_vertices)))
        facet = ptr(facet, FACET_next)

def triangulate(qh: UInt64) raises QhullFailure:
    """qh_triangulate: triangulate the non-simplicial facets of qh.facet_list into tricoplanar facets."""
    var nextfacet: UInt64
    var orig_neighbor = UInt64(0)
    var triangulated_facet_list = UInt64(0)
    var triangulated_vertex_list = Array[UInt64, 1](fill=0)
    var onlygood = u32(qh, QH_ONLYgood)
    if is_true(qh, QH_hasTriangulation):
        return
    if tracing(qh, 1):
        fprintf(qh, 1034, cptr(ferr(qh)), cformat("qh_triangulate: triangulate non-simplicial facets\n"))
    if i32(qh, QH_hull_dim) == 2:
        return
    if is_true(qh, QH_VORONOI):
        clearcenters(qh, AS_VORONOI)
        vertexneighbors(qh)
    set_u32(qh, QH_ONLYgood, 0)
    set_u32(qh, QH_visit_id, u32(qh, QH_visit_id) + 1)
    initmergesets(qh)
    set_ptr(qh, QH_newvertex_list, ptr(qh, QH_vertex_tail))
    var facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        nextfacet = ptr(facet, FACET_next)
        if flag(facet, FACET_visible_BIT) or flag(facet, FACET_simplicial_BIT):
            facet = nextfacet
            continue
        if not triangulated_facet_list:
            triangulated_facet_list = facet
        triangulate_facet(qh, facet, out_ptr(triangulated_vertex_list))
        facet = nextfacet
    if tracing(qh, 2):
        fprintf(qh, 2047, cptr(ferr(qh)), cformat("qh_triangulate: delete null facets from facetlist f%d.  A null facet has the same first (apex) and second vertices\n"), Int32(getid_(triangulated_facet_list)))
    facet = triangulated_facet_list
    while facet and ptr(facet, FACET_next):
        nextfacet = ptr(facet, FACET_next)
        if flag(facet, FACET_visible_BIT):
            facet = nextfacet
            continue
        if ptr(facet, FACET_ridges):
            if set_size(qh, ptr(facet, FACET_ridges)) > 0:
                fprintf(qh, 6161, cptr(ferr(qh)), cformat("qhull internal error (qh_triangulate): ridges still defined for f%d\n"), Int32(facet_id(facet)))
                errexit(qh, qh_ERRqhull, facet, 0)
            set_free(qh, out_at[UInt64](facet + UInt64(FACET_ridges)))
        if elem(ptr(facet, FACET_vertices), 0) == elem(ptr(facet, FACET_vertices), 1):
            zinc_(qh, Ztrinull)
            triangulate_null(qh, facet)
        facet = nextfacet
    if tracing(qh, 2):
        fprintf(qh, 2048, cptr(ferr(qh)), cformat("qh_triangulate: delete %d or more mirrored facets.  Mirrored facets have the same vertices due to a null facet\n"), Int32(set_size(qh, ptr(qh, QH_degen_mergeset))))
    set_ptr(qh, QH_visible_list, ptr(qh, QH_facet_tail))
    while True:
        var merge = set_dellast(ptr(qh, QH_degen_mergeset))
        if not merge:
            break
        var facet1 = ptr(merge, MERGE_facet1)
        var facet2 = ptr(merge, MERGE_facet2)
        var mergetype = i32(merge, MERGE_mergetype)
        mem_free(qh, merge, Int32(MERGE_SIZE))
        if mergetype == MRGmirror:
            zinc_(qh, Ztrimirror)
            triangulate_mirror(qh, facet1, facet2)
    freemergesets(qh)
    if tracing(qh, 2):
        fprintf(qh, 2049, cptr(ferr(qh)), cformat("qh_triangulate: update neighbor lists for vertices from v%d\n"), Int32(vgetid_(triangulated_vertex_list[0])))
    set_ptr(qh, QH_newvertex_list, triangulated_vertex_list[0])
    set_ptr(qh, QH_visible_list, 0)
    update_vertexneighbors(qh)
    resetlists(qh, 0, 0)
    if tracing(qh, 2):
        fprintf(qh, 2050, cptr(ferr(qh)), cformat("qh_triangulate: identify degenerate tricoplanar facets from f%d\n"), Int32(getid_(triangulated_facet_list)))
    if tracing(qh, 2):
        fprintf(qh, 2051, cptr(ferr(qh)), cformat("qh_triangulate: and replace facet->f.triowner with tricoplanar facets that own center, normal, etc.\n"))
    facet = triangulated_facet_list
    while facet and ptr(facet, FACET_next):
        if flag(facet, FACET_tricoplanar_BIT) and not flag(facet, FACET_visible_BIT):
            var neighbors = ptr(facet, FACET_neighbors)
            var neighbor_n = set_size(qh, neighbors)
            for neighbor_i in range(Int(neighbor_n)):
                var neighbor = elem(neighbors, Int32(neighbor_i))
                if neighbor_i == 0:
                    if flag(neighbor, FACET_tricoplanar_BIT):
                        orig_neighbor = ptr(neighbor, FACET_f)
                    else:
                        orig_neighbor = neighbor
                else:
                    var otherfacet: UInt64
                    if flag(neighbor, FACET_tricoplanar_BIT):
                        otherfacet = ptr(neighbor, FACET_f)
                    else:
                        otherfacet = neighbor
                    if orig_neighbor == otherfacet:
                        zinc_(qh, Ztridegen)
                        set_flag(facet, FACET_degenerate_BIT, True)
                        break
        facet = ptr(facet, FACET_next)
    if i32(qh, QH_IStracing) >= 4:
        printlists(qh)
    if tracing(qh, 2):
        fprintf(qh, 2052, cptr(ferr(qh)), cformat("qh_triangulate: delete visible facets -- non-simplicial, null, and mirrored facets\n"))
    var owner = UInt64(0)
    var visible = UInt64(0)
    facet = triangulated_facet_list
    while facet and ptr(facet, FACET_next):
        nextfacet = ptr(facet, FACET_next)
        if flag(facet, FACET_visible_BIT):
            if flag(facet, FACET_tricoplanar_BIT):
                delfacet(qh, facet)
                set_i32(qh, QH_num_visible, i32(qh, QH_num_visible) - 1)
            else:
                if visible and not owner:
                    if tracing(qh, 2):
                        fprintf(qh, 2053, cptr(ferr(qh)), cformat("qh_triangulate: delete f%d.  All tricoplanar facets degenerate for non-simplicial facet\n"), Int32(facet_id(visible)))
                    delfacet(qh, visible)
                    set_i32(qh, QH_num_visible, i32(qh, QH_num_visible) - 1)
                visible = facet
                owner = 0
        elif flag(facet, FACET_tricoplanar_BIT):
            if ptr(facet, FACET_f) != visible or visible == 0:
                fprintf(qh, 6162, cptr(ferr(qh)), cformat("qhull internal error (qh_triangulate): tricoplanar facet f%d not owned by its visible, non-simplicial facet f%d\n"), Int32(facet_id(facet)), Int32(getid_(visible)))
                errexit2(qh, qh_ERRqhull, facet, visible)
            if owner:
                set_ptr(facet, FACET_f, owner)
            elif not flag(facet, FACET_degenerate_BIT):
                owner = facet
                nextfacet = ptr(visible, FACET_next)
                set_flag(facet, FACET_keepcentrum_BIT, True)
                set_ptr(facet, FACET_coplanarset, ptr(visible, FACET_coplanarset))
                set_ptr(facet, FACET_outsideset, ptr(visible, FACET_outsideset))
                set_ptr(visible, FACET_coplanarset, 0)
                set_ptr(visible, FACET_outsideset, 0)
                if not is_true(qh, QH_TRInormals):
                    set_ptr(visible, FACET_center, 0)
                    set_ptr(visible, FACET_normal, 0)
                delfacet(qh, visible)
                set_i32(qh, QH_num_visible, i32(qh, QH_num_visible) - 1)
        set_flag(facet, FACET_degenerate_BIT, False)
        facet = nextfacet
    if visible and not owner:
        if tracing(qh, 2):
            fprintf(qh, 2054, cptr(ferr(qh)), cformat("qh_triangulate: all tricoplanar facets degenerate for last non-simplicial facet f%d\n"), Int32(facet_id(visible)))
        delfacet(qh, visible)
        set_i32(qh, QH_num_visible, i32(qh, QH_num_visible) - 1)
    set_u32(qh, QH_ONLYgood, onlygood)
    if is_true(qh, QH_CHECKfrequently):
        checkpolygon(qh, ptr(qh, QH_facet_list))
    set_u32(qh, QH_hasTriangulation, 1)

def triangulate_facet(qh: UInt64, facet_a: UInt64, first_vertex_out: SetOut) raises QhullFailure:
    """qh_triangulate_facet: triangulate a non-simplicial facet from its first (highest id) vertex."""
    var first_vertex = out_addr(first_vertex_out)
    var numnew = Array[Int32, 1](fill=0)
    if tracing(qh, 3):
        fprintf(qh, 3020, cptr(ferr(qh)), cformat("qh_triangulate_facet: triangulate facet f%d\n"), Int32(facet_id(facet_a)))
    set_u32(qh, QH_first_newfacet, u32(qh, QH_facet_id))
    if i32(qh, QH_IStracing) >= 4:
        printfacet(qh, ferr(qh), facet_a)
    var np = first_(ptr(facet_a, FACET_neighbors))
    while np and load[UInt64](np):
        var neighbor = load[UInt64](np)
        np += 8
        set_flag(neighbor, FACET_seen_BIT, False)
        set_flag(neighbor, FACET_coplanarhorizon_BIT, False)
    if (i32(qh, QH_CENTERtype) == AS_VORONOI and not ptr(facet_a, FACET_center)
            and fabs_(load[Float64](ptr(facet_a, FACET_normal) + UInt64(Int(i32(qh, QH_hull_dim) - 1) * 8)))
            >= f64(qh, QH_ANGLEround) * ZERO_DELAUNAY):
        set_ptr(facet_a, FACET_center, facetcenter(qh, ptr(facet_a, FACET_vertices)))
    set_ptr(qh, QH_newfacet_list, ptr(qh, QH_facet_tail))
    set_ptr(qh, QH_visible_list, ptr(qh, QH_facet_tail))
    set_u32(facet_a, FACET_visitid, u32(qh, QH_visit_id))
    var apex = elem(ptr(facet_a, FACET_vertices), 0)
    _ = makenew_nonsimplicial(qh, facet_a, apex, out_ptr(numnew))
    willdelete(qh, facet_a, UInt64(0))
    var newfacet = ptr(qh, QH_newfacet_list)
    while newfacet and ptr(newfacet, FACET_next):
        set_flag(newfacet, FACET_tricoplanar_BIT, True)
        set_ptr(newfacet, FACET_f, facet_a)
        set_flag(newfacet, FACET_degenerate_BIT, False)
        set_flag(newfacet, FACET_upperdelaunay_BIT, flag(facet_a, FACET_upperdelaunay_BIT))
        set_flag(newfacet, FACET_good_BIT, flag(facet_a, FACET_good_BIT))
        if is_true(qh, QH_TRInormals):
            set_flag(newfacet, FACET_keepcentrum_BIT, True)
            if ptr(facet_a, FACET_normal):
                set_ptr(newfacet, FACET_normal, mem_alloc(qh, i32(qh, QH_normal_size)))
                _ = external_call["memcpy", UInt64](ptr(newfacet, FACET_normal), ptr(facet_a, FACET_normal),
                                                    UInt64(Int(i32(qh, QH_normal_size))))
            if i32(qh, QH_CENTERtype) == AS_CENTRUM:
                set_ptr(newfacet, FACET_center, getcentrum(qh, newfacet))
            elif i32(qh, QH_CENTERtype) == AS_VORONOI and ptr(facet_a, FACET_center):
                set_ptr(newfacet, FACET_center, mem_alloc(qh, i32(qh, QH_center_size)))
                _ = external_call["memcpy", UInt64](ptr(newfacet, FACET_center), ptr(facet_a, FACET_center),
                                                    UInt64(Int(i32(qh, QH_center_size))))
        else:
            set_flag(newfacet, FACET_keepcentrum_BIT, False)
            set_ptr(newfacet, FACET_normal, ptr(facet_a, FACET_normal))
            set_ptr(newfacet, FACET_center, ptr(facet_a, FACET_center))
        set_f64(newfacet, FACET_offset, f64(facet_a, FACET_offset))
        set_f64(newfacet, FACET_maxoutside, f64(facet_a, FACET_maxoutside))
        newfacet = ptr(newfacet, FACET_next)
    _ = matchnewfacets(qh)
    zinc_(qh, Ztricoplanar)
    zadd_(qh, Ztricoplanartot, numnew[0])
    zmax_(qh, Ztricoplanarmax, numnew[0])
    if not load[UInt64](first_vertex):
        store[UInt64](first_vertex, ptr(qh, QH_newvertex_list))
    set_ptr(qh, QH_newvertex_list, 0)
    set_ptr(qh, QH_visible_list, 0)
    update_vertexneighbors(qh)
    resetlists(qh, 0, 0)

def triangulate_link(qh: UInt64, oldfacet_a: UInt64, facet_a: UInt64, oldfacet_b: UInt64, facet_b: UInt64) raises QhullFailure:
    """qh_triangulate_link: relink facet_a to facet_b via null oldfacet_a or mirrored oldfacet_a and oldfacet_b."""
    var errmirror = False
    if oldfacet_a == oldfacet_b:
        if tracing(qh, 3):
            fprintf(qh, 3052, cptr(ferr(qh)), cformat("qh_triangulate_link: relink neighbors f%d and f%d of null facet f%d\n"), Int32(facet_id(facet_a)), Int32(facet_id(facet_b)), Int32(facet_id(oldfacet_a)))
    else:
        if tracing(qh, 3):
            fprintf(qh, 3021, cptr(ferr(qh)), cformat("qh_triangulate_link: relink neighbors f%d and f%d of mirrored facets f%d and f%d\n"), Int32(facet_id(facet_a)), Int32(facet_id(facet_b)), Int32(facet_id(oldfacet_a)), Int32(facet_id(oldfacet_b)))
    if set_in(ptr(facet_a, FACET_neighbors), facet_b) != 0:
        if set_in(ptr(facet_b, FACET_neighbors), facet_a) == 0:
            errmirror = True
        elif (not flag(facet_a, FACET_redundant_BIT) or not flag(facet_b, FACET_redundant_BIT)
                or not hasmerge(ptr(qh, QH_degen_mergeset), MRGmirror, facet_a, facet_b)):
            appendmergeset(qh, facet_a, facet_b, MRGmirror, 0.0, 1.0)
    elif set_in(ptr(facet_b, FACET_neighbors), facet_a) != 0:
        errmirror = True
    if errmirror:
        fprintf(qh, 6163, cptr(ferr(qh)), cformat("qhull internal error (qh_triangulate_link): neighbors f%d and f%d do not match for null facet or mirrored facets f%d and f%d\n"), Int32(facet_id(facet_a)), Int32(facet_id(facet_b)), Int32(facet_id(oldfacet_a)), Int32(facet_id(oldfacet_b)))
        errexit2(qh, qh_ERRqhull, facet_a, facet_b)
    set_replace(qh, ptr(facet_b, FACET_neighbors), oldfacet_b, facet_a)
    set_replace(qh, ptr(facet_a, FACET_neighbors), oldfacet_a, facet_b)

def triangulate_mirror(qh: UInt64, facet_a: UInt64, facet_b: UInt64) raises QhullFailure:
    """qh_triangulate_mirror: delete two mirrored facets and link their neighbors."""
    if tracing(qh, 3):
        fprintf(qh, 3022, cptr(ferr(qh)), cformat("qh_triangulate_mirror: delete mirrored facets f%d and f%d and link their neighbors\n"), Int32(facet_id(facet_a)), Int32(facet_id(facet_b)))
    var neighbor_n = set_size(qh, ptr(facet_a, FACET_neighbors))
    for k in range(Int(neighbor_n)):
        var neighbor_i = Int32(k)
        var neighbor = elem(ptr(facet_a, FACET_neighbors), neighbor_i)
        var neighbor_b = elem(ptr(facet_b, FACET_neighbors), neighbor_i)
        if neighbor == facet_b and neighbor_b == facet_a:
            continue
        elif flag(neighbor, FACET_redundant_BIT) and flag(neighbor_b, FACET_redundant_BIT):
            if hasmerge(ptr(qh, QH_degen_mergeset), MRGmirror, neighbor, neighbor_b):
                continue
        if flag(neighbor, FACET_visible_BIT) and flag(neighbor_b, FACET_visible_BIT):
            continue
        triangulate_link(qh, facet_a, neighbor, facet_b, neighbor_b)
    willdelete(qh, facet_a, UInt64(0))
    willdelete(qh, facet_b, UInt64(0))

def triangulate_null(qh: UInt64, facet_a: UInt64) raises QhullFailure:
    """qh_triangulate_null: remove a null facet (apex == second vertex), linking its two opposing neighbors."""
    if tracing(qh, 3):
        fprintf(qh, 3023, cptr(ferr(qh)), cformat("qh_triangulate_null: delete null facet f%d\n"), Int32(facet_id(facet_a)))
    var neighbor = elem(ptr(facet_a, FACET_neighbors), 0)
    var otherfacet = elem(ptr(facet_a, FACET_neighbors), 1)
    triangulate_link(qh, facet_a, neighbor, facet_a, otherfacet)
    willdelete(qh, facet_a, UInt64(0))

def vertexintersect(qh: UInt64, vertexset_a_out: SetOut, vertexset_b: UInt64) raises QhullFailure:
    """qh_vertexintersect: intersect *vertexset_a (a temporary set) with vertexset_b."""
    var vertexset_a = out_addr(vertexset_a_out)
    var intersection = vertexintersect_new(qh, load[UInt64](vertexset_a), vertexset_b)
    set_tempfree(qh, vertexset_a_out)
    store[UInt64](vertexset_a, intersection)
    set_temppush(qh, intersection)

def vertexintersect_new(qh: UInt64, vertexset_a: UInt64, vertexset_b: UInt64) raises QhullFailure -> UInt64:
    """qh_vertexintersect_new: a new set of the vertices of both sorted sets."""
    var intersection = Array[UInt64, 1](fill=set_new(qh, i32(qh, QH_hull_dim) - 1))
    var vertex_a = elem_addr(vertexset_a, 0)
    var vertex_b = elem_addr(vertexset_b, 0)
    while load[UInt64](vertex_a) and load[UInt64](vertex_b):
        if load[UInt64](vertex_a) == load[UInt64](vertex_b):
            set_append(qh, out_ptr(intersection), load[UInt64](vertex_a))
            vertex_a += 8
            vertex_b += 8
        else:
            if u32(load[UInt64](vertex_a), VERTEX_id) > u32(load[UInt64](vertex_b), VERTEX_id):
                vertex_a += 8
            else:
                vertex_b += 8
    return intersection[0]

def vertexsubset(vertexset_a: UInt64, vertexset_b: UInt64) -> UInt32:
    """qh_vertexsubset: True if the sorted vertexset_a is a subset of the sorted vertexset_b."""
    var vertex_a = elem_addr(vertexset_a, 0)
    var vertex_b = elem_addr(vertexset_b, 0)
    while True:
        if not load[UInt64](vertex_a):
            return 1
        if not load[UInt64](vertex_b):
            return 0
        if u32(load[UInt64](vertex_a), VERTEX_id) > u32(load[UInt64](vertex_b), VERTEX_id):
            return 0
        if load[UInt64](vertex_a) == load[UInt64](vertex_b):
            vertex_a += 8
        vertex_b += 8


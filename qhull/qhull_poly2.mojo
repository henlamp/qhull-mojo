# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Polyhedron checks, initial simplex, ridge handling and triangulation (poly2_r.c)."""
from cstdio import cformat, VERSION
from qhull_errors import QhullFailure
from std.ffi import external_call
from std.math import floor, sqrt
from qhull import Maybe, cstr, errexit, fprintf, maybe
from qhull_layout import *
from qhull_libqhull import addpoint, errexit2, joggle_restart, partitionall, partitioncoplanar
from qhull_geom2 import (
    detroundoff, detsimplex, facetcenter, findgooddist, inthresholds, maxmin, maxouter, maxsimplex,
    orientoutside, outerinner, scalelast, vertex_bestdist,
)
from qhull_global import PRINTnone, PRINTsummary, option
from qhull_geom import (
    checkflipped, distplane_value, fabs_, facet_id, ferr, findbest, findbesthorizon, findbestnew, findfacet_all,
    getdistance, fmax_, furthest_id, getangle, getcenter, getcentrum, getid_, point_id, pointid, setfacetplane,
    vertexneighbors, ZERO_DELAUNAY,
)
from qhull_mem import mem_alloc, mem_free
from qhull_merge import MRGmirror, appendmergeset, checkdelridge, freemergesets, hasmerge, initmergesets, willdelete
from qhull_poly import (
    ALL, AS_VORONOI, UINT_MAX, appendfacet, appendvertex, delfacet, gethash, makenew_nonsimplicial,
    makenew_simplicial, matchnewfacets, matchvertices, newfacet, otherfacet_, removefacet, set_index_, tracing,
    update_vertexneighbors, vertex_id, vgetid_,
)
from qhull_random import RANDOM_MAX, random_int
from qhull_set import (
    set_addnth, set_append, set_check, set_compact, set_del, set_dellast, set_delnthsorted, set_equal,
    set_equal_skip, set_free, set_in, set_index, set_new, set_new_delnthsorted, set_print, set_replace,
    set_size, set_temp, set_tempfree, set_temppush, set_truncate, set_zero,
)
from qhull_stat import newstats, wval_, zval_, wmax_, wmin_, zadd_, zinc_, zmax_
from qhull_user import errprint, printfacetlist, printhelp_narrowhull
from qhull_io import printfacet, printpoint, printvertexlist
from refs import CBool, Ref, Set, clear
from structs import DUPLICATE_RIDGE, Facet, MERGE_RIDGE, QhT, Ridge, Vertex

comptime ORIENT_CLOCK = False  # qh_ORIENTclock
comptime AS_CENTRUM: Int32 = 2  # qh_AScentrum
comptime qh_INITIALsearch: Int32 = 6
comptime qh_MAXnarrow: Float64 = -0.99999999
comptime qh_WARNnarrow: Float64 = -0.999999999999999
comptime qh_PRINTgeom: Int32 = 7
comptime qh_RESETvisible = True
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
def ridge_id(ridge: Ref[Ridge]) -> Int64:
    return Int64(Int32(ridge[].id))

# --- poly2_r.c ---

def addfacetvertex(qh: Ref[QhT], facet: Ref[Facet], newvertex: Ref[Vertex]) raises QhullFailure -> Bool:
    """qh_addfacetvertex: adds newvertex to facet's vertices (sorted by decreasing id) unless there."""
    var vertex_i: Int32 = 0
    var isnew = True
    var vertices = facet[].vertices
    if vertices:
        var vertex_n = set_size(qh, vertices)
        while vertex_i < vertex_n:
            var vertex = vertices[Int(vertex_i)]
            if vertex[].id < newvertex[].id:
                break
            elif vertex[].id == newvertex[].id:
                isnew = False
                break
            vertex_i += 1
    if isnew:
        set_addnth(qh, facet[].vertices, vertex_i, newvertex)
    return isnew

def addhash(newelem: Ref[Facet], hashtable: Set[Facet], hashsize: Int32, hash: Int32):
    """qh_addhash: adds newelem to the open-addressed hashtable at hash unless there."""
    var scan = hash
    var e = hashtable[Int(scan)]
    while e:
        if e == newelem:
            break
        scan += 1
        if scan >= hashsize:
            scan = 0
        e = hashtable[Int(scan)]
    if not e:
        hashtable[Int(scan)] = newelem.of[Facet]()

def check_bestdist(qh: Ref[QhT]) raises QhullFailure:
    """qh_check_bestdist: checks that all points are below maxouter of their best facet."""
    var waserror = False
    var unassigned: Bool
    var errfacet1 = Ref[Facet]()
    var errfacet2 = Ref[Facet]()
    var facetlist = Ref[Facet]()
    var dist: Float64
    var maxdist = -REALmax
    var numpart = Int32(0)
    var notgood: Int32 = 0
    var notverified: Int32 = 0
    if tracing(qh, 1):
        fprintf(qh, 1020, ferr(qh).address, cformat("qh_check_bestdist: check points below nearest facet.  Facet_list f%d\n"), Int32(facet_id(qh[].facet_list)))
    var maxoutside = maxouter(qh)
    maxoutside += qh[].DISTround
    if tracing(qh, 1):
        fprintf(qh, 1021, ferr(qh).address, cformat("qh_check_bestdist: check that all points are within %2.2g of best facet\n"), Float64(maxoutside))
    var facets = pointfacet(qh)
    if qh[].PRINTprecision:
        fprintf(qh, 8091, ferr(qh).address, cformat("\nqhull output completed.  Verifying that %d points are\nbelow %2.2g of the nearest %sfacet.\n"), Int32(set_size(qh, facets)), Float64(maxoutside), (cstr("good ") if qh[].ONLYgood else cstr("")).address)
    var facet_n = set_size(qh, facets)
    for facet_i in range(Int(facet_n)):
        var facet = facets[Int(Int32(facet_i))]
        if facet:
            unassigned = False
        else:
            unassigned = True
            facet = qh[].facet_list
        var point = point_(qh, Int32(facet_i))
        if point == qh[].GOODpointp:
            continue
        dist = distplane_value(qh, point, facet)
        numpart += 1
        var bestfacet = findbesthorizon(qh, not IScheckmax, point, facet, NOupper, dist,
                                        numpart)
        if maxdist < dist:
            maxdist = dist
        if dist > maxoutside:
            var isnotgood = False
            if qh[].ONLYgood and not bestfacet[].has(Facet.GOOD):
                bestfacet = findgooddist(qh, point, bestfacet, dist, facetlist)
                isnotgood = not (Bool(bestfacet) and dist > maxoutside)
            if isnotgood:
                notgood += 1
            else:
                waserror = True
                fprintf(qh, 6109, ferr(qh).address, cformat("qhull precision error (qh_check_bestdist): point p%d is outside facet f%d, distance= %6.8g maxoutside= %6.8g\n"), Int32(facet_i), Int32(facet_id(bestfacet)), Float64(dist), Float64(maxoutside))
                if errfacet1 != bestfacet:
                    errfacet2 = errfacet1
                    errfacet1 = bestfacet
        elif unassigned and dist < -qh[].MAXcoplanar:
            notverified += 1
    set_tempfree(qh, facets)
    if notverified != 0 and not qh[].DELAUNAY and qh[].PRINTprecision:
        fprintf(qh, 8092, ferr(qh).address, cformat("\n%d points were well inside the hull.  If the hull contains\na lens-shaped component, these points were not verified.  Use\noptions 'Qci Tv' to verify all points.\n"), Int32(notverified))
    if maxdist > qh[].outside_err:
        fprintf(qh, 6110, ferr(qh).address, cformat("qhull precision error (qh_check_bestdist): a coplanar point is %6.2g from convex hull.  The maximum value is qh.outside_err (%6.2g)\n"), Float64(maxdist), Float64(qh[].outside_err))
        errexit2(qh, qh_ERRprec, errfacet1, errfacet2)
    elif waserror and qh[].outside_err > REALmax / 2:
        errexit2(qh, qh_ERRprec, errfacet1, errfacet2)
    if qh[].IStracing != 0:
        fprintf(qh, 20, ferr(qh).address, cformat("qh_check_bestdist: max distance outside %2.2g\n"), Float64(maxdist))

def check_maxout(qh: Ref[QhT]) raises QhullFailure:
    """qh_check_maxout: updates qh.min_vertex and qh.max_outside from the actual vertex and point distances."""
    var facetlist = Ref[Facet]()
    var maxbestfacet = Ref[Facet]()
    var dist: Float64
    var nearest: Float64
    var maxpoint = Ref[Float64]()
    var numpart = Int32(0)
    var notgood: Int32 = 0
    if tracing(qh, 1):
        fprintf(qh, 1022, ferr(qh).address, cformat("qh_check_maxout: check and update qh.min_vertex %2.2g and qh.max_outside %2.2g\n"), Float64(qh[].min_vertex), Float64(qh[].max_outside))
    var minvertex_base = fmin_(qh[].min_vertex, -(qh[].ONEmerge + qh[].DISTround))
    var maxoutside: Float64 = 0.0
    var mindist: Float64 = 0.0
    var minvertex = qh[].vertex_list
    var maxfacet = qh[].facet_list
    var minfacet = maxfacet
    var maxpointfacet = maxfacet
    var print0 = qh[].PRINTout[0]
    if qh[].VERTEXneighbors and (
            qh[].PRINTsummary or qh[].KEEPinside or qh[].KEEPcoplanar
            or qh[].TRACElevel != 0 or qh[].PRINTstatistics or qh[].VERIFYoutput
            or qh[].CHECKfrequently or print0 == PRINTsummary or print0 == PRINTnone):
        if tracing(qh, 1):
            fprintf(qh, 1023, ferr(qh).address, cformat("qh_check_maxout: determine actual minvertex\n"))
        var vertices = pointvertex(qh)
        var vertex = qh[].vertex_list
        while vertex and vertex[].next:
            for neighbor in vertex[].neighbors:
                zinc_(qh, Zdistvertex)
                dist = distplane_value(qh, vertex[].point, neighbor)
                if dist < mindist:
                    if (qh[].min_vertex / minvertex_base > WIDEmaxoutside
                            and (qh[].PRINTprecision or not qh[].ALLOWwide)):
                        nearest = vertex_bestdist(qh, neighbor[].vertices)
                        fprintf(qh, 7083, ferr(qh).address, cformat("Qhull precision warning: in post-processing (qh_check_maxout) p%d(v%d) is %2.2g below f%d nearest vertices %2.2g\n"), Int32(pointid(qh, vertex[].point)), Int32(vertex_id(vertex)), Float64(dist), Int32(facet_id(neighbor)), Float64(nearest))
                    mindist = dist
                    minvertex = vertex
                    minfacet = neighbor
                if (-dist > qh[].TRACEdist or dist > qh[].TRACEdist
                        or neighbor == qh[].tracefacet or vertex == qh[].tracevertex):
                    nearest = vertex_bestdist(qh, neighbor[].vertices)
                    fprintf(qh, 8093, ferr(qh).address, cformat("qh_check_maxout: p%d(v%d) is %.2g from f%d nearest vertices %2.2g\n"), Int32(pointid(qh, vertex[].point)), Int32(vertex_id(vertex)), Float64(dist), Int32(facet_id(neighbor)), Float64(nearest))
            vertex = vertex[].next
        if qh[].MERGING:
            wmin_(qh, Wminvertex, qh[].min_vertex)
        qh[].min_vertex = mindist
        set_tempfree(qh, vertices)
    if tracing(qh, 1):
        fprintf(qh, 1055, ferr(qh).address, cformat("qh_check_maxout: determine actual maxoutside\n"))
    var maxoutside_base = fmax_(qh[].max_outside, qh[].ONEmerge + qh[].DISTround)
    var facets = pointfacet(qh)
    var facet_n = set_size(qh, facets)
    for facet_i in range(Int(facet_n)):
        var facet = facets[Int(Int32(facet_i))]
        if facet:
            var point = point_(qh, Int32(facet_i))
            if point == qh[].GOODpointp:
                continue
            zinc_(qh, Ztotcheck)
            dist = distplane_value(qh, point, facet)
            numpart += 1
            var bestfacet = findbesthorizon(qh, IScheckmax, point, facet, not NOupper,
                                            dist, numpart)
            if bestfacet and dist >= maxoutside:
                var isnotgood = False
                if qh[].ONLYgood and not bestfacet[].has(Facet.GOOD):
                    bestfacet = findgooddist(qh, point, bestfacet, dist, facetlist)
                    isnotgood = not (Bool(bestfacet) and dist > maxoutside)
                if isnotgood:
                    notgood += 1
                elif (dist / maxoutside_base > WIDEmaxoutside
                        and (qh[].PRINTprecision or not qh[].ALLOWwide)):
                    nearest = vertex_bestdist(qh, bestfacet[].vertices)
                    if nearest < fmax_(qh[].ONEmerge, qh[].max_outside) * qh_RATIOcoplanaroutside * 2:
                        fprintf(qh, 7087, ferr(qh).address, cformat("Qhull precision warning: in post-processing (qh_check_maxout) p%d for f%d is %2.2g above twisted facet f%d nearest vertices %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Float64(dist), Int32(facet_id(bestfacet)), Float64(nearest))
                    else:
                        fprintf(qh, 7088, ferr(qh).address, cformat("Qhull precision warning: in post-processing (qh_check_maxout) p%d for f%d is %2.2g above hidden facet f%d nearest vertices %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Float64(dist), Int32(facet_id(bestfacet)), Float64(nearest))
                    maxbestfacet = bestfacet
                maxoutside = dist
                maxfacet = bestfacet
                maxpoint = point
                maxpointfacet = facet
            if dist > qh[].TRACEdist or (Bool(bestfacet) and bestfacet == qh[].tracefacet):
                fprintf(qh, 8094, ferr(qh).address, cformat("qh_check_maxout: p%d is %.2g above f%d\n"), Int32(pointid(qh, point)), Float64(dist), Int32(facet_id(bestfacet) if bestfacet else Int64(UINT_MAX)))
    zadd_(qh, Zcheckpart, numpart)
    set_tempfree(qh, facets)
    wval_(qh, Wmaxout) = maxoutside - qh[].max_outside
    wmax_(qh, Wmaxoutside, qh[].max_outside)
    if not qh[].APPROXhull and maxoutside > qh[].DISTround:
        var facet = qh[].facet_list
        while facet and facet[].next:
            if maxoutside < facet[].maxoutside:
                if not qh[].KEEPcoplanar:
                    maxoutside = facet[].maxoutside
                elif maxoutside + qh[].DISTround < facet[].maxoutside:
                    fprintf(qh, 7082, ferr(qh).address, cformat("Qhull precision warning (qh_check_maxout): f%d.maxoutside (%4.4g) is greater than computed qh.max_outside (%2.2g) + qh.DISTround (%2.2g).  It should be less than or equal\n"), Int32(facet_id(facet)), Float64(facet[].maxoutside), Float64(maxoutside), Float64(qh[].DISTround))
            facet = facet[].next
    qh[].max_outside = maxoutside
    nearcoplanar(qh)
    qh[].maxoutdone = True
    if tracing(qh, 1):
        fprintf(qh, 1024, ferr(qh).address, cformat("qh_check_maxout:  p%d(v%d) is qh.min_vertex %2.2g below facet f%d.  Point p%d for f%d is qh.max_outside %2.2g above f%d.  %d points are outside of not-good facets\n"), Int32(pointid(qh, minvertex[].point)), Int32(vertex_id(minvertex)), Float64(qh[].min_vertex), Int32(facet_id(minfacet)), Int32(pointid(qh, maxpoint)), Int32(facet_id(maxpointfacet)), Float64(qh[].max_outside), Int32(facet_id(maxfacet)), Int32(notgood))
    if not qh[].ALLOWwide:
        var onemerge = qh[].ONEmerge
        if maxoutside / maxoutside_base > WIDEmaxoutside:
            fprintf(qh, 6297, ferr(qh).address, cformat("Qhull precision error (qh_check_maxout): large increase in qh.max_outside during post-processing dist %2.2g (%.1fx).  See warning QH0032/QH0033.  Allow with 'Q12' (allow-wide) and 'Pp'\n"), Float64(maxoutside), Float64(maxoutside / maxoutside_base))
            errexit(qh, qh_ERRwide, maxbestfacet, None)
        elif not qh[].APPROXhull and maxoutside_base > (onemerge * WIDEmaxoutside2):
            if maxoutside > (onemerge * WIDEmaxoutside2):
                fprintf(qh, 6298, ferr(qh).address, cformat("Qhull precision error (qh_check_maxout): a facet merge, vertex merge, vertex, or coplanar point produced a wide facet %2.2g (%.1fx). Trace with option 'TWn' to identify the merge.   Allow with 'Q12' (allow-wide)\n"), Float64(maxoutside_base), Float64(maxoutside_base / (onemerge + qh[].DISTround)))
                errexit(qh, qh_ERRwide, maxbestfacet, None)
        elif qh[].min_vertex / minvertex_base > WIDEmaxoutside:
            fprintf(qh, 6354, ferr(qh).address, cformat("Qhull precision error (qh_check_maxout): large increase in qh.min_vertex during post-processing dist %2.2g (%.1fx).  See warning QH7083.  Allow with 'Q12' (allow-wide) and 'Pp'\n"), Float64(qh[].min_vertex), Float64(qh[].min_vertex / minvertex_base))
            errexit(qh, qh_ERRwide, minfacet, None)
        elif minvertex_base < -(onemerge * WIDEmaxoutside2):
            if qh[].min_vertex < -(onemerge * WIDEmaxoutside2):
                fprintf(qh, 6380, ferr(qh).address, cformat("Qhull precision error (qh_check_maxout): a facet or vertex merge produced a wide facet: v%d below f%d distance %2.2g (%.1fx). Trace with option 'TWn' to identify the merge.  Allow with 'Q12' (allow-wide)\n"), Int32(vertex_id(minvertex)), Int32(facet_id(minfacet)), Float64(mindist), Float64(-qh[].min_vertex / (onemerge + qh[].DISTround)))
                errexit(qh, qh_ERRwide, minfacet, None)

def check_output(qh: Ref[QhT]) raises QhullFailure:
    """qh_check_output: checks the topology, flipped facets and convexity of the hull."""
    var i = Int32(0)
    if qh[].STOPcone:
        return
    if qh[].VERIFYoutput or qh[].IStracing != 0 or qh[].CHECKfrequently:
        checkpolygon(qh, qh[].facet_list)
        checkflipped_all(qh, qh[].facet_list)
        checkconvex(qh, qh[].facet_list, ALGORITHMfault)
    elif not qh[].MERGING and newstats(qh, Int(qh[].qhstat.precision), i):
        checkflipped_all(qh, qh[].facet_list)
        checkconvex(qh, qh[].facet_list, ALGORITHMfault)

def check_point(qh: Ref[QhT], point: Ref[Float64], facet: Ref[Facet], mut maxoutside: Float64, mut maxdist: Float64,
                mut errfacet1: Ref[Facet], mut errfacet2: Ref[Facet], mut errcount: Int32) raises QhullFailure:
    """qh_check_point: reports point if it is above maxoutside of facet."""
    var dist: Float64
    dist = distplane_value(qh, point, facet)
    if maxdist < dist:
        maxdist = dist
    if dist > maxoutside:
        errcount = errcount + 1
        if errfacet1 != facet:
            errfacet2 = errfacet1
            errfacet1 = facet
        if errcount < MAXcheckpoint:
            var nearest = vertex_bestdist(qh, facet[].vertices)
            fprintf(qh, 6111, ferr(qh).address, cformat("qhull precision error: point p%d is outside facet f%d, distance= %6.8g maxoutside= %6.8g nearest vertices %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Float64(dist), Float64(maxoutside), Float64(nearest))

def check_points(qh: Ref[QhT]) raises QhullFailure:
    """qh_check_points: checks that all points are below the outer planes of all facets."""
    var errfacet1 = Ref[Facet]()
    var errfacet2 = Ref[Facet]()
    var maxoutside: Float64
    var maxdist: Float64
    var errcount: Int32
    var total: Float64
    maxoutside = maxouter(qh)
    maxoutside += qh[].DISTround
    maxdist = -REALmax
    if tracing(qh, 1):
        fprintf(qh, 1025, ferr(qh).address, cformat("qh_check_points: check all points below %2.2g of all facet planes\n"), Float64(maxoutside))
    if qh[].num_good != 0:
        total = Float64(qh[].num_good) * Float64(qh[].num_points)
    else:
        total = Float64(qh[].num_facets) * Float64(qh[].num_points)
    if total >= VERIFYdirect and not qh[].maxoutdone:
        if qh[].SKIPcheckmax and qh[].MERGING:
            fprintf(qh, 7075, ferr(qh).address, cformat("qhull input warning: merging without checking outer planes('Q5' or 'Po').  Verify may report that a point is outside of a facet.\n"))
        check_bestdist(qh)
    else:
        var testouter = Bool(qh[].maxoutdone)  # qh_MAXoutside is set
        comptime if not qh_QUICKhelp:
            if qh[].MERGEexact:
                fprintf(qh, 7076, ferr(qh).address, cformat("qhull input warning: exact merge ('Qx').  Verify may report that a point is outside of a facet.  See qh-optq.htm#Qx\n"))
            elif qh[].SKIPcheckmax or qh[].NOnearinside:
                fprintf(qh, 7077, ferr(qh).address, cformat("qhull input warning: no outer plane check ('Q5') or no processing of near-inside points ('Q8').  Verify may report that a point is outside of a facet.\n"))
        if qh[].PRINTprecision:
            var good = cstr("good ") if qh[].ONLYgood else cstr("")
            if testouter:
                fprintf(qh, 8098, ferr(qh).address, cformat("\nOutput completed.  Verifying that all points are below outer planes of\nall %sfacets.  Will make %2.0f distance computations.\n"), good.address, Float64(total))
            else:
                fprintf(qh, 8099, ferr(qh).address, cformat("\nOutput completed.  Verifying that all points are below %2.2g of\nall %sfacets.  Will make %2.0f distance computations.\n"), Float64(maxoutside), good.address, Float64(total))
        var facet = qh[].facet_list
        while facet and facet[].next:
            var current = facet
            facet = facet[].next
            if not current[].has(Facet.GOOD) and qh[].ONLYgood:
                continue
            if current[].has(Facet.FLIPPED):
                continue
            if not current[].normal:
                fprintf(qh, 7061, ferr(qh).address, cformat("qhull warning (qh_check_points): missing normal for facet f%d\n"), Int32(facet_id(current)))
                if not errfacet1:
                    errfacet1 = current
                continue
            if testouter:
                maxoutside = current[].maxoutside + 2 * qh[].DISTround
            errcount = 0
            var dim = Int(qh[].hull_dim)
            var point = qh[].first_point
            var pointtemp = point + Int(qh[].num_points) * dim
            while point < pointtemp:
                if point != qh[].GOODpointp:
                    check_point(qh, point, current, maxoutside, maxdist, errfacet1, errfacet2,
                                errcount)
                point += dim
            for other in qh[].other_points:
                if other != qh[].GOODpointp:
                    check_point(qh, other, current, maxoutside, maxdist, errfacet1, errfacet2,
                                errcount)
            if errcount >= MAXcheckpoint:
                fprintf(qh, 6422, ferr(qh).address, cformat("qhull precision error (qh_check_points): %d additional points outside facet f%d, maxdist= %6.8g\n"), Int32(errcount - MAXcheckpoint + 1), Int32(facet_id(current)), Float64(maxdist))
        if maxdist > qh[].outside_err:
            fprintf(qh, 6112, ferr(qh).address, cformat("qhull precision error (qh_check_points): a coplanar point is %6.2g from convex hull.  The maximum value(qh.outside_err) is %6.2g\n"), Float64(maxdist), Float64(qh[].outside_err))
            errexit2(qh, qh_ERRprec, errfacet1, errfacet2)
        elif Bool(errfacet1) and qh[].outside_err > REALmax / 2:
            errexit2(qh, qh_ERRprec, errfacet1, errfacet2)
        if qh[].IStracing != 0:
            fprintf(qh, 21, ferr(qh).address, cformat("qh_check_points: max distance outside %2.2g\n"), Float64(maxdist))

def checkconvex(qh: Ref[QhT], facetlist: Ref[Facet], fault: Int32) raises QhullFailure:
    """qh_checkconvex: checks that each facet is not flipped and that its ridges are convex."""
    var errfacet1 = Ref[Facet]()
    var errfacet2 = Ref[Facet]()
    var dist: Float64
    var centrum: Ref[Float64]
    var waserror = False
    var centrum_warning = False
    var tempcentrum = False
    var first_nonsimplicial = False
    var tested_simplicial: Bool
    var allsimplicial: Bool
    if qh[].ZEROcentrum:
        if tracing(qh, 1):
            fprintf(qh, 1064, ferr(qh).address, cformat("qh_checkconvex: check that facets are not-flipped and for qh.ZEROcentrum that simplicial vertices are below their neighbor (dist<0.0)\n"))
        first_nonsimplicial = True
    elif not qh[].MERGING:
        if tracing(qh, 1):
            fprintf(qh, 1026, ferr(qh).address, cformat("qh_checkconvex: check that facets are not-flipped and that simplicial vertices are convex by qh.DISTround ('En', 'Rn')\n"))
        first_nonsimplicial = True
    elif tracing(qh, 1):
        fprintf(qh, 1062, ferr(qh).address, cformat("qh_checkconvex: check that facets are not-flipped and that their centrums are convex by qh.DISTround ('En', 'Rn') \n"))
    if not qh[].RERUN:
        zval_(qh, Zconcaveridges) = 0
        zval_(qh, Zcoplanarridges) = 0
    var facet = facetlist
    while facet and facet[].next:
        var current = facet
        facet = facet[].next
        if current[].has(Facet.FLIPPED):
            joggle_restart(qh, "flipped facet")
            fprintf(qh, 6113, ferr(qh).address, cformat("qhull precision error: f%d is flipped (interior point is outside)\n"), Int32(facet_id(current)))
            errfacet1 = current
            waserror = True
            continue
        if current[].has(Facet.TRICOPLANAR):
            continue
        if qh[].MERGING and (not qh[].ZEROcentrum or not current[].has(Facet.SIMPLICIAL)):
            allsimplicial = False
            tested_simplicial = False
        else:
            allsimplicial = True
            tested_simplicial = True
            var neighbors = current[].neighbors
            var neighbor_n = set_size(qh, neighbors) if neighbors else 0
            for neighbor_i in range(Int(neighbor_n)):
                var neighbor = current[].neighbors[Int(Int32(neighbor_i))]
                if neighbor[].has(Facet.TRICOPLANAR):
                    continue
                if not neighbor[].has(Facet.SIMPLICIAL):
                    allsimplicial = False
                    continue
                var vertex = current[].vertices[Int(Int32(neighbor_i))]
                dist = distplane_value(qh, vertex[].point, neighbor)
                if dist >= -qh[].DISTround:
                    if fault == DATAfault:
                        joggle_restart(qh, "non-convex initial simplex")
                        if dist > qh[].DISTround:
                            fprintf(qh, 6114, ferr(qh).address, cformat("qhull precision error: initial simplex is not convex, since p%d(v%d) is %6.4g above opposite f%d\n"), Int32(pointid(qh, vertex[].point)), Int32(vertex_id(vertex)), Float64(dist), Int32(facet_id(neighbor)))
                        else:
                            fprintf(qh, 6379, ferr(qh).address, cformat("qhull precision error: initial simplex is not convex, since p%d(v%d) is within roundoff of opposite facet f%d (dist %6.4g)\n"), Int32(pointid(qh, vertex[].point)), Int32(vertex_id(vertex)), Int32(facet_id(neighbor)), Float64(dist))
                        errexit(qh, qh_ERRsingular, neighbor, None)
                    if dist > qh[].DISTround:
                        zinc_(qh, Zconcaveridges)
                        joggle_restart(qh, "concave ridge")
                        fprintf(qh, 6115, ferr(qh).address, cformat("qhull precision error: f%d is concave to f%d, since p%d(v%d) is %6.4g above f%d\n"), Int32(facet_id(current)), Int32(facet_id(neighbor)), Int32(pointid(qh, vertex[].point)), Int32(vertex_id(vertex)), Float64(dist), Int32(facet_id(neighbor)))
                        errfacet1 = current
                        errfacet2 = neighbor
                        waserror = True
                    elif qh[].ZEROcentrum:
                        if dist > 0.0:
                            zinc_(qh, Zcoplanarridges)
                            joggle_restart(qh, "coplanar ridge")
                            fprintf(qh, 6116, ferr(qh).address, cformat("qhull precision error: f%d is clearly not convex to f%d, since p%d(v%d) is %6.4g above or coplanar with f%d with qh.ZEROcentrum\n"), Int32(facet_id(current)), Int32(facet_id(neighbor)), Int32(pointid(qh, vertex[].point)), Int32(vertex_id(vertex)), Float64(dist), Int32(facet_id(neighbor)))
                            errfacet1 = current
                            errfacet2 = neighbor
                            waserror = True
                    else:
                        zinc_(qh, Zcoplanarridges)
                        joggle_restart(qh, "coplanar ridge")
                        if qh[].IStracing != 0:
                            fprintf(qh, 22, ferr(qh).address, cformat("qhull precision error: f%d is coplanar to f%d, since p%d(v%d) is within %6.4g of f%d, during p%d\n"), Int32(facet_id(current)), Int32(facet_id(neighbor)), Int32(pointid(qh, vertex[].point)), Int32(vertex_id(vertex)), Float64(dist), Int32(facet_id(neighbor)), Int32(furthest_id(qh)))
        if not allsimplicial:
            if first_nonsimplicial:
                if tracing(qh, 1):
                    fprintf(qh, 1063, ferr(qh).address, cformat("qh_checkconvex: starting with f%d, also check that centrums of non-simplicial ridges are below their neighbors (dist<0.0)\n"), Int32(facet_id(current)))
                first_nonsimplicial = False
            if qh[].CENTERtype == AS_CENTRUM:
                if not current[].center:
                    current[].center = getcentrum(qh, current)
                centrum = current[].center
            else:
                if not centrum_warning and not current[].has(Facet.SIMPLICIAL):
                    centrum_warning = True
                    fprintf(qh, 7062, ferr(qh).address, cformat("qhull warning: recomputing centrums for convexity test.  This may lead to false, precision errors.\n"))
                centrum = getcentrum(qh, current)
                tempcentrum = True
            for neighbor in current[].neighbors:
                if neighbor[].has(Facet.SIMPLICIAL) and tested_simplicial:
                    continue
                if neighbor[].has(Facet.TRICOPLANAR):
                    continue
                zinc_(qh, Zdistconvex)
                dist = distplane_value(qh, centrum, neighbor)
                if dist > qh[].DISTround:
                    zinc_(qh, Zconcaveridges)
                    joggle_restart(qh, "concave ridge")
                    fprintf(qh, 6117, ferr(qh).address, cformat("qhull precision error: f%d is concave to f%d.  Centrum of f%d is %6.4g above f%d\n"), Int32(facet_id(current)), Int32(facet_id(neighbor)), Int32(facet_id(current)), Float64(dist), Int32(facet_id(neighbor)))
                    errfacet1 = current
                    errfacet2 = neighbor
                    waserror = True
                elif dist >= 0.0:
                    zinc_(qh, Zcoplanarridges)
                    joggle_restart(qh, "coplanar ridge")
                    fprintf(qh, 6118, ferr(qh).address, cformat("qhull precision error: f%d is coplanar or concave to f%d.  Centrum of f%d is %6.4g above f%d\n"), Int32(facet_id(current)), Int32(facet_id(neighbor)), Int32(facet_id(current)), Float64(dist), Int32(facet_id(neighbor)))
                    errfacet1 = current
                    errfacet2 = neighbor
                    waserror = True
            if tempcentrum:
                mem_free(qh, centrum, qh[].normal_size)
    if waserror and not qh[].FORCEoutput:
        errexit2(qh, qh_ERRprec, errfacet1, errfacet2)

def checkfacet(qh: Ref[QhT], facet: Ref[Facet], newmerge: Bool, mut waserrorp: CBool) raises QhullFailure:
    """qh_checkfacet: checks the consistency of facet (sets, neighbors, ridges, vertex order); sets *waserrorp
    on an error."""
    var errother = Ref[Facet]()
    var errridge = Ref[Ridge]()
    var previousid: UInt32 = 0x7FFFFFFF  # INT_MAX
    var waserror = False
    var last_v = qh[].hull_dim - 2
    var fid = facet_id(facet)
    if tracing(qh, 4):
        fprintf(qh, 4088, ferr(qh).address, cformat("qh_checkfacet: check f%d newmerge? %d\n"), Int32(fid), Int32(newmerge))
    if facet[].id >= qh[].facet_id:
        fprintf(qh, 6414, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): unknown facet id f%d >= qh.facet_id (%d)\n"), Int32(fid), Int32(qh[].facet_id))
        waserror = True
    if facet[].visitid > qh[].visit_id:
        fprintf(qh, 6415, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): expecting f%d.visitid <= qh.visit_id (%d).  Got visitid %d\n"), Int32(fid), Int32(qh[].visit_id), Int32(facet[].visitid))
        waserror = True
    if facet[].has(Facet.VISIBLE) and not qh[].NEWtentative:
        fprintf(qh, 6119, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): facet f%d is on qh.visible_list\n"), Int32(fid))
        errexit(qh, qh_ERRqhull, facet, None)
    if (facet[].has(Facet.REDUNDANT) and not facet[].has(Facet.VISIBLE)
            and set_size(qh, qh[].degen_mergeset) == 0):
        fprintf(qh, 6399, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): redundant facet f%d not on qh.visible_list\n"), Int32(fid))
        waserror = True
    if (facet[].has(Facet.DEGENERATE) and not facet[].has(Facet.VISIBLE)
            and set_size(qh, qh[].degen_mergeset) == 0):
        fprintf(qh, 6400, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): degenerate facet f%d is not on qh.visible_list and qh.degen_mergeset is empty\n"), Int32(fid))
        waserror = True
    if not facet[].normal:
        fprintf(qh, 6120, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): facet f%d does not have a normal\n"), Int32(fid))
        waserror = True
    if not facet[].has(Facet.NEWFACET):
        if facet[].has(Facet.DUPRIDGE):
            fprintf(qh, 6349, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): f%d is 'dupridge' but it is not a newfacet on qh.newfacet_list f%d\n"), Int32(fid), Int32(getid_(qh[].newfacet_list)))
            waserror = True
        if facet[].has(Facet.NEWMERGE):
            fprintf(qh, 6383, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): f%d is 'newmerge' but it is not a newfacet on qh.newfacet_list f%d.  Missing call to qh_reducevertices\n"), Int32(fid), Int32(getid_(qh[].newfacet_list)))
            waserror = True
    var uid = facet[].id
    set_check(qh, facet[].vertices, cstr("vertices for f"), uid)
    set_check(qh, facet[].ridges, cstr("ridges for f"), uid)
    set_check(qh, facet[].outsideset, cstr("outsideset for f"), uid)
    set_check(qh, facet[].coplanarset, cstr("coplanarset for f"), uid)
    set_check(qh, facet[].neighbors, cstr("neighbors for f"), uid)
    var vp = facet[].vertices.first()
    while vp and vp[]:
        var vertex = vp[]
        vp += 1
        if vertex[].has(Vertex.DELETED):
            fprintf(qh, 6121, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): deleted vertex v%d in f%d\n"), Int32(vertex_id(vertex)), Int32(fid))
            errprint(qh, cstr("ERRONEOUS"), None, None, None, vertex)
            waserror = True
        if vertex[].id >= previousid:
            fprintf(qh, 6122, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): vertices of f%d are not in descending id order at v%d\n"), Int32(fid), Int32(vertex_id(vertex)))
            waserror = True
            break
        previousid = vertex[].id
    var numneighbors = set_size(qh, facet[].neighbors)
    var numvertices = set_size(qh, facet[].vertices)
    var numridges = set_size(qh, facet[].ridges)
    var dim = qh[].hull_dim
    var degenerate = facet[].has(Facet.DEGENERATE)
    var redundant = facet[].has(Facet.REDUNDANT)
    if facet[].has(Facet.SIMPLICIAL):
        if numvertices + numneighbors != 2 * dim and not degenerate and not redundant:
            fprintf(qh, 6123, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): for simplicial facet f%d, #vertices %d + #neighbors %d != 2*qh->hull_dim\n"), Int32(fid), Int32(numvertices), Int32(numneighbors))
            set_print(qh, ferr(qh), cstr(""), facet[].neighbors)
            waserror = True
    else:
        if (not newmerge and (numvertices < dim or numneighbors < dim) and not degenerate and not redundant):
            fprintf(qh, 6124, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): for facet f%d, #vertices %d or #neighbors %d < qh->hull_dim\n"), Int32(fid), Int32(numvertices), Int32(numneighbors))
            waserror = True
        if (numridges < numneighbors
                or (dim == 3 and numvertices > numridges and not qh[].NEWfacets)
                or (dim == 2 and numridges + numvertices + numneighbors != 6)):
            if not degenerate and not redundant:
                fprintf(qh, 6125, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): for facet f%d, #ridges %d < #neighbors %d or(3-d) > #vertices %d or(2-d) not all 2\n"), Int32(fid), Int32(numridges), Int32(numneighbors), Int32(numvertices))
                waserror = True
    for neighbor in facet[].neighbors:
        if neighbor == MERGE_RIDGE or neighbor == DUPLICATE_RIDGE:
            fprintf(qh, 6126, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): facet f%d still has a MERGEridge or DUPLICATEridge neighbor\n"), Int32(fid))
            errexit(qh, qh_ERRqhull, facet, None)
        if neighbor[].has(Facet.VISIBLE):
            fprintf(qh, 6401, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): facet f%d has deleted neighbor f%d (qh.visible_list)\n"), Int32(fid), Int32(facet_id(neighbor)))
            errother = neighbor
            waserror = True
        neighbor[].put(Facet.SEEN, True)
    var np = facet[].neighbors.first()
    while np and np[]:
        var neighbor = np[]
        np += 1
        if not set_in(neighbor[].neighbors, facet):
            fprintf(qh, 6127, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): facet f%d has neighbor f%d, but f%d does not have neighbor f%d\n"), Int32(fid), Int32(facet_id(neighbor)), Int32(facet_id(neighbor)), Int32(fid))
            errother = neighbor
            waserror = True
        if not neighbor[].has(Facet.SEEN):
            fprintf(qh, 6128, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): facet f%d has a duplicate neighbor f%d\n"), Int32(fid), Int32(facet_id(neighbor)))
            errother = neighbor
            waserror = True
        neighbor[].put(Facet.SEEN, False)
    for ridge in facet[].ridges:
        set_check(qh, ridge[].vertices, cstr("vertices for r"), ridge[].id)
        ridge[].put(Ridge.SEEN, False)
    var rp = facet[].ridges.first()
    while rp and rp[]:
        var ridge = rp[]
        rp += 1
        if ridge[].has(Ridge.SEEN):
            fprintf(qh, 6129, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): facet f%d has a duplicate ridge r%d\n"), Int32(fid), Int32(ridge_id(ridge)))
            errridge = ridge
            waserror = True
        ridge[].put(Ridge.SEEN, True)
        var numRvertices = set_size(qh, ridge[].vertices)
        if numRvertices != dim - 1:
            fprintf(qh, 6130, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): ridge between f%d and f%d has %d vertices\n"), Int32(facet_id(ridge[].top)), Int32(facet_id(ridge[].bottom)), Int32(numRvertices))
            errridge = ridge
            waserror = True
        var neighbor = otherfacet_(ridge, facet)
        neighbor[].put(Facet.SEEN, True)
        if not set_in(facet[].neighbors, neighbor):
            fprintf(qh, 6131, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): for facet f%d, neighbor f%d of ridge r%d not in facet\n"), Int32(fid), Int32(facet_id(neighbor)), Int32(ridge_id(ridge)))
            errridge = ridge
            waserror = True
        if not facet[].has(Facet.NEWFACET) and not neighbor[].has(Facet.NEWFACET):
            if (not ridge[].has(Ridge.TESTED)) or ridge[].has(Ridge.NONCONVEX) or ridge[].has(Ridge.MERGEVERTEX):
                fprintf(qh, 6384, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): ridge r%d is nonconvex (%d), mergevertex (%d) or not tested (%d) for facet f%d, neighbor f%d\n"), Int32(ridge_id(ridge)), Int32(ridge[].has(Ridge.NONCONVEX)), Int32(ridge[].has(Ridge.MERGEVERTEX)), Int32(ridge[].has(Ridge.TESTED)), Int32(fid), Int32(facet_id(neighbor)))
                errridge = ridge
                waserror = True
    if not facet[].has(Facet.SIMPLICIAL):
        for neighbor in facet[].neighbors:
            if not neighbor[].has(Facet.SEEN):
                fprintf(qh, 6132, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): facet f%d does not have a ridge for neighbor f%d\n"), Int32(fid), Int32(facet_id(neighbor)))
                errother = neighbor
                waserror = True
            var intersection = vertexintersect_new(qh, facet[].vertices,
                                                                         neighbor[].vertices)
            set_temppush(qh, intersection)
            for vertex in facet[].vertices:
                vertex[].put(Vertex.SEEN, False)
                vertex[].put(Vertex.SEEN2, False)
            for vertex in intersection:
                vertex[].put(Vertex.SEEN, True)
            for ridge in facet[].ridges:
                if neighbor != otherfacet_(ridge, facet):
                    continue
                for vertex in ridge[].vertices:
                    if not vertex[].has(Vertex.SEEN):
                        fprintf(qh, 6133, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): vertex v%d in r%d not in f%d intersect f%d\n"), Int32(vertex_id(vertex)), Int32(ridge_id(ridge)), Int32(fid), Int32(facet_id(neighbor)))
                        errexit(qh, qh_ERRqhull, facet, ridge)
                    vertex[].put(Vertex.SEEN2, True)
            if not newmerge:
                for vertex in intersection:
                    if not vertex[].has(Vertex.SEEN2):
                        if not qh[].MERGING:
                            fprintf(qh, 6420, ferr(qh).address, cformat("qhull topology error (qh_checkfacet): vertex v%d in f%d intersect f%d but not in a ridge.  Last point was p%d\n"), Int32(vertex_id(vertex)), Int32(fid), Int32(facet_id(neighbor)), Int32(furthest_id(qh)))
                            if not qh[].FORCEoutput:
                                errprint(qh, cstr("ERRONEOUS"), facet, neighbor, None, vertex)
                                errexit(qh, qh_ERRtopology, None, None)
                        elif tracing(qh, 4):
                            fprintf(qh, 4025, ferr(qh).address, cformat("qh_checkfacet: vertex v%d in f%d intersect f%d but not in a ridge.  Repaired by qh_remove_extravertices in qh_reducevertices\n"), Int32(vertex_id(vertex)), Int32(fid), Int32(facet_id(neighbor)))
            set_tempfree(qh, intersection)
    else:
        var np = facet[].neighbors.first()
        while np and np[]:
            var neighbor = np[]
            np += 1
            if neighbor[].has(Facet.SIMPLICIAL) and not degenerate and not neighbor[].has(Facet.DEGENERATE):
                var skip_a = set_index_(facet[].neighbors, np)
                var skip_b = set_index(neighbor[].neighbors, facet)
                if (skip_a < 0 or skip_b < 0
                        or set_equal_skip(facet[].vertices, skip_a, neighbor[].vertices, skip_b) == 0):
                    fprintf(qh, 6135, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): facet f%d skip %d and neighbor f%d skip %d do not match \n"), Int32(fid), Int32(skip_a), Int32(facet_id(neighbor)), Int32(skip_b))
                    errother = neighbor
                    waserror = True
    if (not newmerge and qh[].CHECKduplicates and dim < 5
            and (qh[].IStracing > 2 or qh[].CHECKfrequently)):
        var ridges = facet[].ridges
        var ridge_n = set_size(qh, ridges) if ridges else 0
        for ridge_i in range(Int(ridge_n)):
            var ridge = ridges[Int(Int32(ridge_i))]
            if not ridge[].has(Ridge.MERGEVERTEX):
                for i in range(ridge_i + 1, Int(ridge_n)):
                    var ridge2 = ridges[Int(Int32(i))]
                    if ridge[].vertices[Int(last_v)] == ridge2[].vertices[Int(last_v)]:
                        if ridge[].vertices[0] == ridge2[].vertices[0]:
                            if set_equal(ridge[].vertices, ridge2[].vertices) != 0:
                                fprintf(qh, 6294, ferr(qh).address, cformat("qhull internal error (qh_checkfacet): ridges r%d and r%d (f%d) have the same vertices\n"), Int32(ridge_id(ridge)), Int32(ridge_id(ridge2)), Int32(fid))
                                errridge = ridge
                                waserror = True
    if waserror:
        errprint(qh, cstr("ERRONEOUS"), facet, errother, errridge, None)
        waserrorp = True

def checkflipped_all(qh: Ref[QhT], facetlist: Ref[Facet]) raises QhullFailure:
    """qh_checkflipped_all: checks that no facet of facetlist is flipped."""
    var waserror = False
    var dist = Float64(0)
    if facetlist == qh[].facet_list:
        zval_(qh, Zflippedfacets) = 0
    var facet = facetlist
    while facet and facet[].next:
        if facet[].normal and not checkflipped(qh, facet, maybe(dist), not ALL):
            fprintf(qh, 6136, ferr(qh).address, cformat("qhull precision error: facet f%d is flipped, distance= %6.12g\n"), Int32(facet_id(facet)), Float64(dist))
            if not qh[].FORCEoutput:
                errprint(qh, cstr("ERRONEOUS"), facet, None, None, None)
                waserror = True
        facet = facet[].next
    if waserror:
        fprintf(qh, 8101, ferr(qh).address, cformat("\nA flipped facet occurs when its distance to the interior point is\ngreater than or equal to %2.2g, the maximum roundoff error.\n"), Float64(-qh[].DISTround))
        errexit(qh, qh_ERRprec, None, None)

def checklists(qh: Ref[QhT], facetlist_in: Ref[Facet]) raises QhullFailure -> Bool:
    """qh_checklists: checks the links of facetlist and qh.vertex_list (no loops, previous links, known ids);
    truncates a list at a bad element.  Returns False on an error."""
    var facetlist = facetlist_in
    var errorfacet = Ref[Facet]()
    var errorfacet2 = Ref[Facet]()
    var errorvertex = Ref[Vertex]()
    var waserror = False
    var newseen = False
    var nextseen = False
    var newvertexseen = False
    var visibleseen = False
    var vertexlist = qh[].vertex_list
    var previousvertex = Ref[Vertex]()
    if facetlist == qh[].newfacet_list or facetlist == qh[].visible_list:
        if tracing(qh, 2):
            fprintf(qh, 2110, ferr(qh).address, cformat("qh_checklists: check qh.%s_list f%d and qh.vertex_list v%d\n"), (cstr("newfacet") if facetlist == qh[].newfacet_list else cstr("visible")).address, Int32(facet_id(facetlist)), Int32(vgetid_(vertexlist)))
    elif tracing(qh, 2):
        fprintf(qh, 2111, ferr(qh).address, cformat("qh_checklists: check %slist f%d and qh.vertex_list v%d\n"), (cstr("qh.facet_") if facetlist == qh[].facet_list else cstr("facet")).address, Int32(getid_(facetlist)), Int32(vgetid_(vertexlist)))
    if facetlist:
        var tail = qh[].facet_tail
        if not tail or tail[].id != 0 or Bool(tail[].next):
            fprintf(qh, 6397, ferr(qh).address, cformat("qhull internal error (qh_checklists): either qh.facet_tail f%d is NULL, or its id is not 0, or its next is not NULL\n"), Int32(getid_(tail)))
            errexit(qh, qh_ERRqhull, tail, None)
        var previousfacet = None if facetlist == qh[].facet_list else facetlist[].previous
        qh[].visit_id = qh[].visit_id + 1
        var visit_id = qh[].visit_id
        var facet = facetlist
        while facet and facet[].next:
            if facet[].visitid >= visit_id or facet[].id >= qh[].facet_id:
                waserror = True
                errorfacet = facet
                errorfacet2 = previousfacet
                if facet[].visitid == visit_id:
                    fprintf(qh, 6039, ferr(qh).address, cformat("qhull internal error (qh_checklists): f%d already in facetlist causing an infinite loop ... f%d > f%d ... > f%d > f%d.  Truncate facetlist at f%d\n"), Int32(facet_id(facet)), Int32(facet_id(facet)), Int32(facet_id(facet[].next)), Int32(getid_(previousfacet)), Int32(facet_id(facet)), Int32(getid_(previousfacet)))
                else:
                    fprintf(qh, 6350, ferr(qh).address, cformat("qhull internal error (qh_checklists): unknown or overwritten facet f%d, either id >= qh.facet_id (%d) or f.visitid %u > qh.visit_id %u.  Facetlist terminated at previous facet f%d\n"), Int32(facet_id(facet)), Int32(qh[].facet_id), UInt32(facet[].visitid), UInt32(visit_id), Int32(getid_(previousfacet)))
                if previousfacet:
                    previousfacet[].next = qh[].facet_tail
                else:
                    facetlist = qh[].facet_tail
                break
            facet[].visitid = visit_id
            if facet[].previous != previousfacet:
                fprintf(qh, 6416, ferr(qh).address, cformat("qhull internal error (qh_checklists): expecting f%d.previous == f%d.  Got f%d\n"), Int32(facet_id(facet)), Int32(getid_(previousfacet)), Int32(getid_(facet[].previous)))
                waserror = True
                errorfacet = facet
                errorfacet2 = facet[].previous
            previousfacet = facet
            if facetlist == qh[].facet_list:
                if facet == qh[].visible_list:
                    if newseen:
                        fprintf(qh, 6285, ferr(qh).address, cformat("qhull internal error (qh_checklists): qh.visible_list f%d is after qh.newfacet_list f%d.  It should be at, before, or NULL\n"), Int32(facet_id(facet)), Int32(getid_(qh[].newfacet_list)))
                        waserror = True
                        errorfacet = facet
                        errorfacet2 = qh[].newfacet_list
                    visibleseen = True
                if facet == qh[].newfacet_list:
                    newseen = True
                if facet == qh[].facet_next:
                    nextseen = True
            facet = facet[].next
        if facetlist == qh[].facet_list:
            var fnext = qh[].facet_next
            var fnew = qh[].newfacet_list
            var fvisible = qh[].visible_list
            if not nextseen and Bool(fnext) and Bool(fnext[].next):
                fprintf(qh, 6369, ferr(qh).address, cformat("qhull internal error (qh_checklists): qh.facet_next f%d for qh_addpoint is not on qh.facet_list f%d\n"), Int32(facet_id(fnext)), Int32(facet_id(facetlist)))
                waserror = True
                errorfacet = fnext
                errorfacet2 = facetlist
            if not newseen and Bool(fnew) and Bool(fnew[].next):
                fprintf(qh, 6286, ferr(qh).address, cformat("qhull internal error (qh_checklists): qh.newfacet_list f%d is not on qh.facet_list f%d\n"), Int32(facet_id(fnew)), Int32(facet_id(facetlist)))
                waserror = True
                errorfacet = fnew
                errorfacet2 = facetlist
            if not visibleseen and Bool(fvisible) and Bool(fvisible[].next):
                fprintf(qh, 6138, ferr(qh).address, cformat("qhull internal error (qh_checklists): qh.visible_list f%d is not on qh.facet_list f%d\n"), Int32(facet_id(fvisible)), Int32(facet_id(facetlist)))
                waserror = True
                errorfacet = fvisible
                errorfacet2 = facetlist
    if vertexlist:
        var vtail = qh[].vertex_tail
        if not vtail or vtail[].id != 0 or Bool(vtail[].next):
            fprintf(qh, 6366, ferr(qh).address, cformat("qhull internal error (qh_checklists): either qh.vertex_tail v%d is NULL, or its id is not 0, or its next is not NULL\n"), Int32(vgetid_(vtail)))
            errprint(qh, cstr("ERRONEOUS"), errorfacet, errorfacet2, None, vtail)
            errexit(qh, qh_ERRqhull, None, None)
        qh[].vertex_visit = qh[].vertex_visit + 1
        var vertex_visit = qh[].vertex_visit
        var vertex = vertexlist
        while vertex and vertex[].next:
            if vertex[].visitid >= vertex_visit or vertex[].id >= qh[].vertex_id:
                waserror = True
                errorvertex = vertex
                if vertex[].visitid == qh[].visit_id:
                    fprintf(qh, 6367, ferr(qh).address, cformat("qhull internal error (qh_checklists): v%d already in vertexlist causing an infinite loop ... v%d > v%d ... > v%d > v%d.  Truncate vertexlist at v%d\n"), Int32(vertex_id(vertex)), Int32(vertex_id(vertex)), Int32(vertex_id(vertex[].next)), Int32(vgetid_(previousvertex)), Int32(vertex_id(vertex)), Int32(vgetid_(previousvertex)))
                else:
                    fprintf(qh, 6368, ferr(qh).address, cformat("qhull internal error (qh_checklists): unknown or overwritten vertex v%d, either id >= qh.vertex_id (%d) or v.visitid %u > qh.visit_id %u.  vertexlist terminated at previous vertex v%d\n"), Int32(vertex_id(vertex)), Int32(qh[].vertex_id), UInt32(vertex[].visitid), UInt32(qh[].visit_id), Int32(vgetid_(previousvertex)))
                if previousvertex:
                    previousvertex[].next = qh[].vertex_tail
                # else: C sets its local vertexlist to qh.vertex_tail, a dead store
                break
            vertex[].visitid = vertex_visit
            if vertex[].previous != previousvertex:
                fprintf(qh, 6427, ferr(qh).address, cformat("qhull internal error (qh_checklists): expecting v%d.previous == v%d.  Got v%d\n"), Int32(vertex_id(vertex)), Int32(vgetid_(previousvertex)), Int32(vgetid_(vertex[].previous)))
                waserror = True
                errorvertex = vertex
            previousvertex = vertex
            if vertex == qh[].newvertex_list:
                newvertexseen = True
            vertex = vertex[].next
        var vnew = qh[].newvertex_list
        if not newvertexseen and Bool(vnew) and Bool(vnew[].next):
            fprintf(qh, 6287, ferr(qh).address, cformat("qhull internal error (qh_checklists): new vertex list v%d is not on vertex list\n"), Int32(vertex_id(vnew)))
            waserror = True
            errorvertex = vnew
    if waserror:
        errprint(qh, cstr("ERRONEOUS"), errorfacet, errorfacet2, None, errorvertex)
        return False
    return True

def checkpolygon(qh: Ref[QhT], facetlist: Ref[Facet]) raises QhullFailure:
    """qh_checkpolygon: checks the consistency of facetlist (facets, vertices, neighbor counts); errexit on an
    error."""
    var errorfacet = Ref[Facet]()
    var errorfacet2 = Ref[Facet]()
    var numfacets: Int32 = 0
    var numvertices: Int32 = 0
    var numridges: Int32 = 0
    var totvneighbors: Int32 = 0
    var totfacetvertices: Int32 = 0
    var waserror = CBool(False)
    var newseen = False
    var newvertexseen = False
    var nextseen = False
    var visibleseen = False
    var checkfacet_now: Bool
    if tracing(qh, 1):
        fprintf(qh, 1027, ferr(qh).address, cformat("qh_checkpolygon: check all facets from f%d, qh.NEWtentative? %d\n"), Int32(facet_id(facetlist)), Int32(qh[].NEWtentative.value))
    if not checklists(qh, facetlist):
        waserror = True
        fprintf(qh, 6374, ferr(qh).address, cformat("qhull internal error: qh_checklists failed in qh_checkpolygon\n"))
        if qh[].num_facets < 4000:
            printlists(qh)
    if facetlist != qh[].facet_list or qh[].ONLYgood:
        nextseen = True
    var facet = facetlist
    while facet and facet[].next:
        if facet == qh[].visible_list:
            visibleseen = True
        if facet == qh[].newfacet_list:
            newseen = True
        if facet[].has(Facet.NEWFACET) and not newseen and not visibleseen:
            fprintf(qh, 6289, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): f%d is 'newfacet' but it is not on qh.newfacet_list f%d or visible_list f%d\n"), Int32(facet_id(facet)), Int32(getid_(qh[].newfacet_list)), Int32(getid_(qh[].visible_list)))
            errexit(qh, qh_ERRqhull, facet, None)
        if not facet[].has(Facet.NEWFACET) and newseen:
            fprintf(qh, 6292, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): f%d is on qh.newfacet_list f%d but it is not 'newfacet'\n"), Int32(facet_id(facet)), Int32(getid_(qh[].newfacet_list)))
            errexit(qh, qh_ERRqhull, facet, None)
        if facet[].has(Facet.VISIBLE) != (visibleseen and not newseen):
            if facet[].has(Facet.VISIBLE):
                fprintf(qh, 6290, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): f%d is 'visible' but it is not on qh.visible_list f%d\n"), Int32(facet_id(facet)), Int32(getid_(qh[].visible_list)))
            else:
                fprintf(qh, 6291, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): f%d is on qh.visible_list f%d but it is not 'visible'\n"), Int32(facet_id(facet)), Int32(facet_id(qh[].newfacet_list)))
            errexit(qh, qh_ERRqhull, facet, None)
        if qh[].NEWtentative:
            checkfacet_now = not facet[].has(Facet.NEWFACET)
        else:
            checkfacet_now = not facet[].has(Facet.VISIBLE)
        if checkfacet_now:
            if not nextseen:
                if facet == qh[].facet_next:
                    nextseen = True
                elif set_size(qh, facet[].outsideset):
                    if not qh[].NARROWhull or facet[].furthestdist >= qh[].MINoutside:
                        fprintf(qh, 6137, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): f%d has outside points before qh.facet_next f%d\n"), Int32(facet_id(facet)), Int32(getid_(qh[].facet_next)))
                        errexit2(qh, qh_ERRqhull, facet, qh[].facet_next)
            numfacets += 1
            checkfacet(qh, facet, False, waserror)
        elif facet[].has(Facet.VISIBLE) and qh[].NEWfacets:
            if not facet[].neighbors.is_empty() or not facet[].ridges.is_empty():
                fprintf(qh, 6376, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): expecting empty f.neighbors and f.ridges for visible facet f%d.  Got %d neighbors and %d ridges\n"), Int32(facet_id(facet)), Int32(set_size(qh, facet[].neighbors)), Int32(set_size(qh, facet[].ridges)))
                errexit(qh, qh_ERRqhull, facet, None)
        facet = facet[].next
    var vertexlist: Ref[Vertex]
    if facetlist == qh[].facet_list:
        vertexlist = qh[].vertex_list
    elif facetlist == qh[].newfacet_list:
        vertexlist = qh[].newvertex_list
    else:
        vertexlist = None
    var vertex = vertexlist
    while vertex and vertex[].next:
        checkvertex(qh, vertex, False, waserror)
        if vertex == qh[].newvertex_list:
            newvertexseen = True
        vertex[].put(Vertex.SEEN, False)
        vertex[].visitid = 0
        if vertex[].has(Vertex.NEWFACET) and not newvertexseen and not vertex[].has(Vertex.DELETED):
            fprintf(qh, 6288, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): v%d is 'newfacet' but it is not on new vertex list v%d\n"), Int32(vertex_id(vertex)), Int32(vgetid_(qh[].newvertex_list)))
            errexit(qh, qh_ERRqhull, qh[].visible_list, None)
        vertex = vertex[].next
    facet = facetlist
    while facet and facet[].next:
        if facet[].has(Facet.VISIBLE):
            facet = facet[].next
            continue
        if facet[].has(Facet.SIMPLICIAL):
            numridges += qh[].hull_dim
        else:
            numridges += set_size(qh, facet[].ridges)
        for vertex in facet[].vertices:
            vertex[].visitid = vertex[].visitid + 1
            if not vertex[].has(Vertex.SEEN):
                vertex[].put(Vertex.SEEN, True)
                numvertices += 1
                if point_id(qh, vertex[].point) == qh_IDunknown:
                    fprintf(qh, 6139, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): unknown point %p for vertex v%d first_point %p\n"), vertex[].point.address, Int32(vertex_id(vertex)), qh[].first_point.address)
                    waserror = True
        facet = facet[].next
    qh[].vertex_visit = qh[].vertex_visit + UInt32(numfacets)
    if facetlist == qh[].facet_list:
        if numfacets != qh[].num_facets - qh[].num_visible:
            fprintf(qh, 6140, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): actual number of facets is %d, cumulative facet count is %d - %d visible facets\n"), Int32(numfacets), Int32(qh[].num_facets), Int32(qh[].num_visible))
            waserror = True
        qh[].vertex_visit = qh[].vertex_visit + 1
        if qh[].VERTEXneighbors:
            vertex = qh[].vertex_list
            while vertex and vertex[].next:
                if not vertex[].neighbors:
                    fprintf(qh, 6407, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): missing vertex neighbors for v%d\n"), Int32(vertex_id(vertex)))
                    waserror = True
                set_check(qh, vertex[].neighbors, cstr("neighbors for v"), vertex[].id)
                if not vertex[].has(Vertex.DELETED):
                    totvneighbors += set_size(qh, vertex[].neighbors)
                vertex = vertex[].next
            facet = facetlist
            while facet and facet[].next:
                if not facet[].has(Facet.VISIBLE):
                    totfacetvertices += set_size(qh, facet[].vertices)
                facet = facet[].next
            if totvneighbors != totfacetvertices:
                fprintf(qh, 6141, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): vertex neighbors inconsistent (tot_vneighbors %d != tot_facetvertices %d).  Maybe duplicate or missing vertex\n"), Int32(totvneighbors), Int32(totfacetvertices))
                waserror = True
                vertex = qh[].vertex_list
                while vertex and vertex[].next:
                    if vertex[].has(Vertex.DELETED):
                        vertex = vertex[].next
                        continue
                    qh[].visit_id = qh[].visit_id + 1
                    for neighbor in vertex[].neighbors:
                        if neighbor[].visitid == qh[].visit_id:
                            fprintf(qh, 6275, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): facet f%d occurs twice in neighbors of vertex v%d\n"), Int32(facet_id(neighbor)), Int32(vertex_id(vertex)))
                            errorfacet2 = errorfacet
                            errorfacet = neighbor
                        neighbor[].visitid = qh[].visit_id
                        if not set_in(neighbor[].vertices, vertex):
                            fprintf(qh, 6276, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): facet f%d is a neighbor of vertex v%d but v%d is not a vertex of f%d\n"), Int32(facet_id(neighbor)), Int32(vertex_id(vertex)), Int32(vertex_id(vertex)), Int32(facet_id(neighbor)))
                            errorfacet2 = errorfacet
                            errorfacet = neighbor
                    vertex = vertex[].next
                facet = facetlist
                while facet and facet[].next:
                    if not facet[].has(Facet.VISIBLE):
                        for vertex in facet[].vertices:
                            if not set_in(vertex[].neighbors, facet):
                                fprintf(qh, 6277, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): v%d is a vertex of facet f%d but f%d is not a neighbor of v%d\n"), Int32(vertex_id(vertex)), Int32(facet_id(facet)), Int32(facet_id(facet)), Int32(vertex_id(vertex)))
                                errorfacet2 = errorfacet
                                errorfacet = facet
                    facet = facet[].next
        var expected = qh[].num_vertices - set_size(qh, qh[].del_vertices)
        if numvertices != expected:
            fprintf(qh, 6142, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): actual number of vertices is %d, cumulative vertex count is %d\n"), Int32(numvertices), Int32(expected))
            waserror = True
        if qh[].hull_dim == 2 and numvertices != numfacets:
            fprintf(qh, 6143, ferr(qh).address, cformat("qhull internal error (qh_checkpolygon): #vertices %d != #facets %d\n"), Int32(numvertices), Int32(numfacets))
            waserror = True
        if qh[].hull_dim == 3 and numvertices + numfacets - numridges // 2 != 2:
            fprintf(qh, 7063, ferr(qh).address, cformat("qhull warning: #vertices %d + #facets %d - #edges %d != 2.  A vertex appears twice in a edge list.  May occur during merging.\n"), Int32(numvertices), Int32(numfacets), Int32(numridges // 2))
    if waserror:
        errexit2(qh, qh_ERRqhull, errorfacet, errorfacet2)

def checkvertex(qh: Ref[QhT], vertex: Ref[Vertex], allchecks: Bool, mut waserrorp: CBool) raises QhullFailure:
    """qh_checkvertex: checks vertex (point, id, visitid and, if allchecks, its neighbors); sets *waserrorp on an
    error."""
    var waserror = False
    var errfacet = Ref[Facet]()
    if point_id(qh, vertex[].point) == qh_IDunknown:
        fprintf(qh, 6144, ferr(qh).address, cformat("qhull internal error (qh_checkvertex): unknown point id %p\n"), vertex[].point.address)
        waserror = True
    if vertex[].id >= qh[].vertex_id:
        fprintf(qh, 6145, ferr(qh).address, cformat("qhull internal error (qh_checkvertex): unknown vertex id v%d >= qh.vertex_id (%d)\n"), Int32(vertex_id(vertex)), Int32(qh[].vertex_id))
        waserror = True
    if vertex[].visitid > qh[].vertex_visit:
        fprintf(qh, 6413, ferr(qh).address, cformat("qhull internal error (qh_checkvertex): expecting v%d.visitid <= qh.vertex_visit (%d).  Got visitid %d\n"), Int32(vertex_id(vertex)), Int32(qh[].vertex_visit), Int32(vertex[].visitid))
        waserror = True
    if allchecks and not waserror and not vertex[].has(Vertex.DELETED):
        if set_size(qh, vertex[].neighbors):
            for neighbor in vertex[].neighbors:
                if not set_in(neighbor[].vertices, vertex):
                    fprintf(qh, 6146, ferr(qh).address, cformat("qhull internal error (qh_checkvertex): neighbor f%d does not contain v%d\n"), Int32(facet_id(neighbor)), Int32(vertex_id(vertex)))
                    errfacet = neighbor
                    waserror = True
    if waserror:
        errprint(qh, cstr("ERRONEOUS"), None, None, None, vertex)
        if errfacet:
            errexit(qh, qh_ERRqhull, errfacet, None)
        waserrorp = True

def clearcenters(qh: Ref[QhT], type: Int32) raises QhullFailure:
    """qh_clearcenters: frees the old facet centers and sets qh.CENTERtype; a nop for the same type."""
    if qh[].CENTERtype != type:
        var facet = qh[].facet_list
        while facet and facet[].next:
            if facet[].has(Facet.TRICOPLANAR) and not facet[].has(Facet.KEEPCENTRUM):
                facet[].center = None
            elif qh[].CENTERtype == AS_VORONOI:
                if facet[].center:
                    mem_free(qh, facet[].center, qh[].center_size)
                    facet[].center = None
            else:
                if facet[].center:
                    mem_free(qh, facet[].center, qh[].normal_size)
                    facet[].center = None
            facet = facet[].next
        qh[].CENTERtype = type
    if tracing(qh, 2):
        fprintf(qh, 2043, ferr(qh).address, cformat("qh_clearcenters: switched to center type %d\n"), Int32(type))

def createsimplex(qh: Ref[QhT], vertices: Set[Vertex]) raises QhullFailure:
    """qh_createsimplex: makes qh.facet_list the simplex of vertices (one new facet per vertex)."""
    var toporient = True
    var newfacets = set_temp[Facet](qh, qh[].hull_dim + 1)
    var vertex_n = set_size(qh, vertices)
    var vertex_i: Int32 = 0
    while vertex_i < vertex_n:
        var vertex = vertices[Int(vertex_i)]
        var nf = newfacet(qh)
        nf[].vertices = set_new_delnthsorted(qh, vertices, vertex_n, vertex_i, 0)
        if toporient:
            nf[].put(Facet.TOPORIENT, True)
        appendfacet(qh, nf)
        nf[].put(Facet.NEWFACET, True)
        appendvertex(qh, vertex)
        set_append(qh, newfacets, nf)
        toporient = not toporient
        vertex_i += 1
    var nf = qh[].newfacet_list
    while nf and nf[].next:
        var nth: Int32 = 0
        var facet = qh[].newfacet_list
        while facet and facet[].next:
            if facet != nf:
                nf[].neighbors[Int(nth)] = facet
                nth += 1
            facet = facet[].next
        set_truncate(qh, nf[].neighbors, qh[].hull_dim)
        nf = nf[].next
    set_tempfree(qh, newfacets)
    if tracing(qh, 1):
        fprintf(qh, 1028, ferr(qh).address, cformat("qh_createsimplex: created simplex\n"))

def facet3vertex(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure -> Set[Vertex]:
    """qh_facet3vertex: a temporary set of the vertices of a 3-d facet in qh_ORIENTclock order."""
    var cntprojected: Int32 = 0
    var cntvertices = set_size(qh, facet[].vertices)
    var vertices = set_temp[Vertex](qh, cntvertices)
    if facet[].has(Facet.SIMPLICIAL):
        if cntvertices != 3:
            fprintf(qh, 6147, ferr(qh).address, cformat("qhull internal error (qh_facet3vertex): only %d vertices for simplicial facet f%d\n"), Int32(cntvertices), Int32(facet_id(facet)))
            errexit(qh, qh_ERRqhull, facet, None)
        var fvertices = facet[].vertices
        set_append(qh, vertices, fvertices[0])
        if facet[].has(Facet.TOPORIENT) != ORIENT_CLOCK:
            set_append(qh, vertices, fvertices[1])
        else:
            set_addnth(qh, vertices, 0, fvertices[1])
        set_append(qh, vertices, fvertices[2])
    else:
        var vertex = Ref[Vertex]()
        var firstridge = facet[].ridges[0]
        var ridge = firstridge
        while True:
            ridge = nextridge3d(ridge, facet, maybe(vertex))
            if not ridge:
                break
            set_append(qh, vertices, vertex)
            cntprojected += 1
            if cntprojected > cntvertices or ridge == firstridge:
                break
        if not ridge or cntprojected != cntvertices:
            fprintf(qh, 6148, ferr(qh).address, cformat("qhull internal error (qh_facet3vertex): ridges for facet %d don't match up.  got at least %d\n"), Int32(facet_id(facet)), Int32(cntprojected))
            errexit(qh, qh_ERRqhull, facet, ridge)
    return vertices

def findbestfacet(qh: Ref[QhT], point: Ref[Float64], bestoutside: Bool, mut bestdist: Float64,
                  isoutside: Maybe[CBool]) raises QhullFailure -> Ref[Facet]:
    """qh_findbestfacet: the best facet for point, searching all facets if findbest's facet is below it."""
    var numpart = Int32(0)
    var totpart = Int32(0)
    var bestfacet = findbest(qh, point, qh[].facet_list, bestoutside, False, bestoutside, bestdist,
                             isoutside, totpart)
    if bestdist < -qh[].DISTround:
        bestfacet = findfacet_all(qh, point, False, bestdist, isoutside, numpart)
        totpart += numpart
        if Bool(isoutside) and (
            (Bool(isoutside.value()[]) and bestoutside)
            or (not isoutside.value()[] and bestfacet[].has(Facet.UPPERDELAUNAY))
        ):
            bestfacet = findbest(qh, point, bestfacet, bestoutside, False, bestoutside, bestdist, isoutside,
                                 totpart)
            totpart += numpart
    if tracing(qh, 3):
        fprintf(qh, 3014, ferr(qh).address, cformat("qh_findbestfacet: f%d dist %2.2g isoutside %d totpart %d\n"), Int32(facet_id(bestfacet)), Float64(bestdist), Int32(isoutside.value()[].value if isoutside else UINT_MAX), Int32(totpart))
    return bestfacet

def findgood(qh: Ref[QhT], facetlist: Ref[Facet], goodhorizon: Int32) raises QhullFailure -> Int32:
    """qh_findgood: marks the good facets of facetlist (good vertex, good point, thresholds); returns their
    number."""
    var bestfacet = Ref[Facet]()
    var angle = Float64(0)
    var bestangle = REALmax
    var dist: Float64 = 0
    var numgood: Int32 = 0
    var facet = facetlist
    while facet and facet[].next:
        if facet[].has(Facet.GOOD):
            numgood += 1
        facet = facet[].next
    if qh[].GOODvertex > 0 and not qh[].MERGING:
        facet = facetlist
        while facet and facet[].next:
            if facet[].has(Facet.GOOD) and not isvertex(qh[].GOODvertexp, facet[].vertices):
                facet[].put(Facet.GOOD, False)
                numgood -= 1
            facet = facet[].next
    if qh[].GOODpoint and numgood:
        facet = facetlist
        while facet and facet[].next:
            if facet[].has(Facet.GOOD) and facet[].normal:
                zinc_(qh, Zdistgood)
                dist = distplane_value(qh, qh[].GOODpointp, facet)
                if (qh[].GOODpoint > 0) != (dist > 0.0):
                    facet[].put(Facet.GOOD, False)
                    numgood -= 1
            facet = facet[].next
    if qh[].GOODthreshold and (numgood or goodhorizon or qh[].GOODclosest):
        facet = facetlist
        while facet and facet[].next:
            if facet[].has(Facet.GOOD) and facet[].normal:
                if not inthresholds(qh, facet[].normal, maybe(angle)):
                    facet[].put(Facet.GOOD, False)
                    numgood -= 1
                    if angle < bestangle:
                        bestangle = angle
                        bestfacet = facet
            facet = facet[].next
        if numgood == 0 and (goodhorizon == 0 or qh[].GOODclosest):
            var closest = qh[].GOODclosest
            if closest:
                if closest[].has(Facet.VISIBLE):
                    qh[].GOODclosest = None
                else:
                    _ = inthresholds(qh, closest[].normal, maybe(angle))
                    if angle < bestangle:
                        bestfacet = closest
            if bestfacet and bestfacet != qh[].GOODclosest:
                if qh[].GOODclosest:
                    qh[].GOODclosest[].put(Facet.GOOD, False)
                qh[].GOODclosest = bestfacet
                bestfacet[].put(Facet.GOOD, True)
                numgood += 1
                if tracing(qh, 2):
                    fprintf(qh, 2044, ferr(qh).address, cformat("qh_findgood: f%d is closest(%2.2g) to thresholds\n"), Int32(facet_id(bestfacet)), Float64(bestangle))
                return numgood
        elif qh[].GOODclosest:
            qh[].GOODclosest[].put(Facet.GOOD, False)
            qh[].GOODclosest = None
    zadd_(qh, Zgoodfacet, numgood)
    if tracing(qh, 2):
        fprintf(qh, 2045, ferr(qh).address, cformat("qh_findgood: found %d good facets with %d good horizon and qh.GOODclosest f%d\n"), Int32(numgood), Int32(goodhorizon), Int32(getid_(qh[].GOODclosest)))
    if not numgood and qh[].GOODvertex > 0 and not qh[].MERGING:
        return goodhorizon
    return numgood

def findgood_all(qh: Ref[QhT], facetlist: Ref[Facet]) raises QhullFailure:
    """qh_findgood_all: applies the good-facet tests to all facets of facetlist and sets qh.num_good."""
    var bestfacet = Ref[Facet]()
    var angle = Float64(0)
    var bestangle = REALmax
    var numgood: Int32 = 0
    if (not qh[].GOODvertex and not qh[].GOODthreshold and not qh[].GOODpoint
            and not qh[].SPLITthresholds):
        return
    if not qh[].ONLYgood:
        _ = findgood(qh, qh[].facet_list, 0)
    var facet = facetlist
    while facet and facet[].next:
        if facet[].has(Facet.GOOD):
            numgood += 1
        facet = facet[].next
    var goodvertex = qh[].GOODvertex
    if goodvertex < 0 or (goodvertex > 0 and qh[].MERGING):
        facet = facetlist
        while facet and facet[].next:
            if facet[].has(Facet.GOOD) and (
                (goodvertex > 0) != (Bool(isvertex(qh[].GOODvertexp, facet[].vertices)))
            ):
                numgood -= 1
                if not numgood:
                    if qh[].ONLYgood:
                        fprintf(qh, 7064, ferr(qh).address, cformat("qhull warning: good vertex p%d does not match last good facet f%d.  Ignored.\n"), Int32(pointid(qh, qh[].GOODvertexp)), Int32(facet_id(facet)))
                        return
                    elif goodvertex > 0:
                        fprintf(qh, 7065, ferr(qh).address, cformat("qhull warning: point p%d is not a vertex('QV%d').\n"), Int32(goodvertex - 1), Int32(goodvertex - 1))
                    else:
                        fprintf(qh, 7066, ferr(qh).address, cformat("qhull warning: point p%d is a vertex for every facet('QV-%d').\n"), Int32(-goodvertex - 1), Int32(-goodvertex - 1))
                facet[].put(Facet.GOOD, False)
            facet = facet[].next
    var startgood = numgood
    if qh[].SPLITthresholds:
        facet = facetlist
        while facet and facet[].next:
            if facet[].has(Facet.GOOD):
                if not inthresholds(qh, facet[].normal, maybe(angle)):
                    facet[].put(Facet.GOOD, False)
                    numgood -= 1
                    if angle < bestangle:
                        bestangle = angle
                        bestfacet = facet
            facet = facet[].next
        if not numgood and bestfacet:
            bestfacet[].put(Facet.GOOD, True)
            numgood += 1
            if qh[].IStracing != 0:  # trace0
                fprintf(qh, 23, ferr(qh).address, cformat("qh_findgood_all: f%d is closest(%2.2g) to split thresholds\n"), Int32(facet_id(bestfacet)), Float64(bestangle))
            return
    var closest = qh[].GOODclosest
    if numgood == 1 and not qh[].PRINTgood and closest and closest[].has(Facet.GOOD):
        if tracing(qh, 2):
            fprintf(qh, 2109, ferr(qh).address, cformat("qh_findgood_all: undo selection of qh.GOODclosest f%d since it would fail qh_inthresholds in qh_skipfacet\n"), Int32(facet_id(closest)))
        closest[].put(Facet.GOOD, False)
        numgood = 0
    qh[].num_good = numgood
    if qh[].IStracing != 0:  # trace0
        fprintf(qh, 24, ferr(qh).address, cformat("qh_findgood_all: %d good facets remain out of %d facets\n"), Int32(numgood), Int32(startgood))

def furthestnext(qh: Ref[QhT]) raises QhullFailure:
    """qh_furthestnext: makes the facet with the furthest outside point qh.facet_next."""
    var bestfacet = Ref[Facet]()
    var bestdist = -REALmax
    var facet = qh[].facet_list
    while facet and facet[].next:
        if facet[].outsideset:
            var dist = facet[].furthestdist
            if dist > bestdist:
                bestfacet = facet
                bestdist = dist
        facet = facet[].next
    if bestfacet:
        removefacet(qh, bestfacet)
        prependfacet(qh, bestfacet, qh[].facet_next)
        if tracing(qh, 1):
            fprintf(qh, 1029, ferr(qh).address, cformat("qh_furthestnext: made f%d next facet(dist %.2g)\n"), Int32(facet_id(bestfacet)), Float64(bestdist))

def furthestout(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure:
    """qh_furthestout: makes the furthest outside point the last point of facet's outsideset.

    As in C, the set calls take the iterator's final value (NULL), not bestpoint."""
    var point = Ref[Float64]()
    var bestpoint = Ref[Float64]()
    var dist: Float64
    var bestdist = -REALmax
    var pp = facet[].outsideset.first()
    while pp:
        point = pp[]
        pp += 1
        if not point:
            break
        dist = distplane_value(qh, point, facet)
        zinc_(qh, Zcomputefurthest)
        if dist > bestdist:
            bestpoint = point
            bestdist = dist
    if bestpoint:
        _ = set_del(facet[].outsideset, point)
        set_append(qh, facet[].outsideset, point)
        facet[].furthestdist = bestdist
    facet[].put(Facet.NOTFURTHEST, False)
    if tracing(qh, 3):
        fprintf(qh, 3017, ferr(qh).address, cformat("qh_furthestout: p%d is furthest outside point of f%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)))

def infiniteloop(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure:
    """qh_infiniteloop: errexit for a potential infinite loop."""
    fprintf(qh, 6149, ferr(qh).address, cformat("qhull internal error (qh_infiniteloop): potential infinite loop detected.  If visible, f.replace. If newfacet, f.samecycle\n"))
    errexit(qh, qh_ERRqhull, facet, None)

def initbuild(qh: Ref[QhT]) raises QhullFailure:
    """qh_initbuild: initial simplex, partitioned points and the first facet_next."""
    var dist = Float64(0)
    var isoutside = CBool(False)
    var numpart = Int32(0)
    if qh[].PRINTstatistics:
        fprintf(qh, 9350, ferr(qh).address, cformat("qhull %s Statistics: %s | %s\n"), cformat(VERSION), Ref(to=qh[].rbox_command).address, Ref(to=qh[].qhull_command).address)
        _ = external_call["fflush", Int32](UInt64(0))
    qh[].furthest_id = qh_IDunknown
    qh[].lastreport = 0
    qh[].lastfacets = 0
    qh[].lastmerges = 0
    qh[].lastplanes = 0
    qh[].lastdist = 0
    qh[].ridge_id = 0
    qh[].vertex_id = 0
    qh[].facet_id = 0
    qh[].vertex_visit = 0
    qh[].visit_id = 0
    qh[].maxoutdone = False
    var goodpoint = qh[].GOODpoint
    if goodpoint > 0:
        qh[].GOODpointp = point_(qh, goodpoint - 1)
    elif goodpoint < 0:
        qh[].GOODpointp = point_(qh, -goodpoint - 1)
    var goodvertex = qh[].GOODvertex
    if goodvertex > 0:
        qh[].GOODvertexp = point_(qh, goodvertex - 1)
    elif goodvertex < 0:
        qh[].GOODvertexp = point_(qh, -goodvertex - 1)
    var first_point = qh[].first_point
    if (
        goodpoint != 0
        and (qh[].GOODpointp < first_point
             or qh[].GOODpointp > point_(qh, qh[].num_points - 1))
    ) or (
        goodvertex != 0
        and (qh[].GOODvertexp < first_point
             or qh[].GOODvertexp > point_(qh, qh[].num_points - 1))
    ):
        fprintf(qh, 6150, ferr(qh).address, cformat("qhull input error: either QGn or QVn point is > p%d\n"), Int32(qh[].num_points - 1))
        errexit(qh, qh_ERRinput, None, None)
    var maxpoints = maxmin(
        qh, qh[].first_point, qh[].num_points, qh[].hull_dim)
    if qh[].SCALElast:
        scalelast(qh, qh[].first_point, qh[].num_points, qh[].hull_dim,
                  qh[].MINlastcoord, qh[].MAXlastcoord, qh[].MAXabs_coord)
    detroundoff(qh)
    var lastk = Int(qh[].hull_dim - 1)
    if (qh[].DELAUNAY and qh[].upper_threshold[lastk] > REALmax / 2
            and qh[].lower_threshold[lastk] < -REALmax / 2):
        var i = qh_PRINTEND - 1
        while i >= 0:
            if (qh[].PRINTout[Int(i)] == qh_PRINTgeom and qh[].DROPdim < 0
                    and not qh[].GOODthreshold and not qh[].SPLITthresholds):
                break
            i -= 1
        if i < 0:
            if qh[].UPPERdelaunay:
                qh[].lower_threshold[lastk] = qh[].ANGLEround * ZERO_DELAUNAY
                qh[].GOODthreshold = True
            else:
                qh[].upper_threshold[lastk] = -qh[].ANGLEround * ZERO_DELAUNAY
                if not qh[].GOODthreshold:
                    qh[].SPLITthresholds = True
    if tracing(qh, 4):
        fprintf(qh, 4091, ferr(qh).address, cformat("qh_initbuild: create sentinels for qh.facet_tail and qh.vertex_tail\n"))
    var sentinel = newfacet(qh)
    qh[].facet_tail = sentinel
    qh[].newfacet_list = sentinel
    qh[].facet_list = sentinel
    qh[].num_visible = 0
    qh[].num_vertices = 0
    qh[].num_facets = 0
    var vsentinel = newvertex(qh, None)
    qh[].vertex_tail = vsentinel
    qh[].newvertex_list = vsentinel
    qh[].vertex_list = vsentinel
    var vertices = initialvertices(qh, qh[].hull_dim, maxpoints.of[Float64](),
                                                          qh[].first_point, qh[].num_points)
    initialhull(qh, vertices)
    partitionall(qh, vertices, qh[].first_point, qh[].num_points)
    if qh[].PRINToptions1st or qh[].TRACElevel != 0 or qh[].IStracing != 0:
        if qh[].TRACElevel != 0 or qh[].IStracing != 0:
            fprintf(qh, 8103, ferr(qh).address, cformat("\nTrace level T%d, IStracing %d, point TP%d, merge TM%d, dist TW%2.2g, qh.tracefacet_id %d, traceridge_id %d, tracevertex_id %d, last qh.RERUN %d, %s | %s\n"), Int32(qh[].TRACElevel), Int32(qh[].IStracing), Int32(qh[].TRACEpoint), Int32(qh[].TRACEmerge), Float64(qh[].TRACEdist), Int32(qh[].tracefacet_id), Int32(qh[].traceridge_id), Int32(qh[].tracevertex_id), Int32(qh[].TRACElastrun), Ref(to=qh[].rbox_command).address, Ref(to=qh[].qhull_command).address)
        fprintf(qh, 8104, ferr(qh).address, cformat("Options selected for Qhull %s:\n%s\n"), cformat(VERSION), Ref(to=qh[].qhull_options).address)
    resetlists(qh, False, qh_RESETvisible)
    qh[].facet_next = qh[].facet_list
    furthestnext(qh)
    if qh[].PREmerge:
        qh[].cos_max = qh[].premerge_cos
        qh[].centrum_radius = qh[].premerge_centrum
    if qh[].ONLYgood:
        if qh[].GOODvertex > 0 and qh[].MERGING:
            fprintf(qh, 6151, ferr(qh).address, cformat("qhull input error: 'Qg QVn' (only good vertex) does not work with merging.\nUse 'QJ' to joggle the input or 'Q0' to turn off merging.\n"))
            errexit(qh, qh_ERRinput, None, None)
        if not (qh[].GOODthreshold or qh[].GOODpoint != 0
                or (not qh[].MERGEexact and not qh[].PREmerge and qh[].GOODvertexp)):
            fprintf(qh, 6152, ferr(qh).address, cformat("qhull input error: 'Qg' (ONLYgood) needs a good threshold('Pd0D0'), a good point(QGn or QG-n), or a good vertex with 'QJ' or 'Q0' (QVn).\n"))
            errexit(qh, qh_ERRinput, None, None)
        if (qh[].GOODvertex > 0 and not qh[].MERGING
                and not isvertex(qh[].GOODvertexp, vertices)):
            var facet = findbestnew(qh, qh[].GOODvertexp, qh[].facet_list, dist, False,
                                    maybe(isoutside), numpart)
            zadd_(qh, Zdistgood, numpart)
            if not isoutside:
                fprintf(qh, 6153, ferr(qh).address, cformat("qhull input error: point for QV%d is inside initial simplex.  It can not be made a vertex.\n"), Int32(pointid(qh, qh[].GOODvertexp)))
                errexit(qh, qh_ERRinput, None, None)
            if not addpoint(qh, qh[].GOODvertexp, facet, False):
                set_tempfree(qh, vertices)
                set_tempfree(qh, maxpoints)
                return
        _ = findgood(qh, qh[].facet_list, 0)
    set_tempfree(qh, vertices)
    set_tempfree(qh, maxpoints)
    if tracing(qh, 1):
        fprintf(qh, 1030, ferr(qh).address, cformat("qh_initbuild: initial hull created and points partitioned\n"))

def initialhull(qh: Ref[QhT], vertices: Set[Vertex]) raises QhullFailure:
    """qh_initialhull: the initial simplex from vertices, oriented outward."""
    var dist: Float64
    var minangle = REALmax
    createsimplex(qh, vertices)
    resetlists(qh, False, qh_RESETvisible)
    qh[].facet_next = qh[].facet_list
    qh[].interior_point = getcenter(qh, vertices)
    if qh[].IStracing != 0:
        fprintf(qh, 8105, ferr(qh).address, cformat("qh_initialhull: "))
        printpoint(qh, ferr(qh), cstr("qh.interior_point"), qh[].interior_point)
    var firstfacet = qh[].facet_list
    setfacetplane(qh, firstfacet)
    if firstfacet[].has(Facet.FLIPPED):
        if tracing(qh, 1):
            fprintf(qh, 1065, ferr(qh).address, cformat("qh_initialhull: ignore f%d flipped.  Test qh.interior_point (p-2) for clearly flipped\n"), Int32(facet_id(firstfacet)))
        firstfacet[].put(Facet.FLIPPED, False)
    zinc_(qh, Zdistcheck)
    dist = distplane_value(qh, qh[].interior_point, firstfacet)
    var facet: Ref[Facet]
    if dist > qh[].DISTround:
        if tracing(qh, 1):
            fprintf(qh, 1060, ferr(qh).address, cformat("qh_initialhull: initial orientation incorrect, qh.interior_point is %2.2g from f%d.  Reversing orientation of all facets\n"), Float64(dist), Int32(facet_id(firstfacet)))
        facet = qh[].facet_list
        while facet and facet[].next:
            facet[].put(Facet.TOPORIENT, not facet[].has(Facet.TOPORIENT))
            facet = facet[].next
        setfacetplane(qh, firstfacet)
    facet = qh[].facet_list
    while facet and facet[].next:
        if facet != firstfacet:
            setfacetplane(qh, facet)
        facet = facet[].next
    facet = qh[].facet_list
    while facet and facet[].next:
        if facet[].has(Facet.FLIPPED):
            if tracing(qh, 1):
                fprintf(qh, 1066, ferr(qh).address, cformat("qh_initialhull: ignore f%d flipped.  Test qh.interior_point (p-2) for clearly flipped\n"), Int32(facet_id(facet)))
            facet[].put(Facet.FLIPPED, False)
        zinc_(qh, Zdistcheck)
        dist = distplane_value(qh, qh[].interior_point, facet)
        if dist > qh[].DISTround:
            if tracing(qh, 1):
                fprintf(qh, 1031, ferr(qh).address, cformat("qh_initialhull: initial orientation incorrect, qh.interior_point is %2.2g from f%d.  Either axis-parallel facet or coplanar firstfacet f%d.  Force outside orientation of all facets\n"), Float64(dist), Int32(facet_id(facet)), Int32(facet_id(firstfacet)))
            facet = qh[].facet_list
            while facet and facet[].next:
                facet[].put(Facet.FLIPPED, False)
                facet[].put(Facet.TOPORIENT, not facet[].has(Facet.TOPORIENT))
                _ = orientoutside(qh, facet)
                facet = facet[].next
            break
        facet = facet[].next
    facet = qh[].facet_list
    while facet and facet[].next:
        if not checkflipped(qh, facet, None, ALL):
            if qh[].DELAUNAY and not qh[].ATinfinity:
                joggle_restart(qh, "initial Delaunay cocircular or cospherical")
                if qh[].UPPERdelaunay:
                    fprintf(qh, 6240, ferr(qh).address, cformat("Qhull precision error: initial Delaunay input sites are cocircular or cospherical.  Option 'Qs' searches all points.  Use option 'QJ' to joggle the input, otherwise cannot compute the upper Delaunay triangulation or upper Voronoi diagram of cocircular/cospherical points.\n"))
                else:
                    fprintf(qh, 6239, ferr(qh).address, cformat("Qhull precision error: initial Delaunay input sites are cocircular or cospherical.  Use option 'Qz' for the Delaunay triangulation or Voronoi diagram of cocircular/cospherical points; it adds a point \"at infinity\".  Alternatively use option 'QJ' to joggle the input.  Use option 'Qs' to search all points for the initial simplex.\n"))
                printvertexlist(
                    qh, ferr(qh), cstr("\ninput sites with last coordinate projected to a paraboloid\n"),
                    qh[].facet_list, None, ALL)
                errexit(qh, qh_ERRinput, None, None)
            else:
                joggle_restart(qh, "initial simplex is flat")
                fprintf(qh, 6154, ferr(qh).address, cformat("Qhull precision error: Initial simplex is flat (facet %d is coplanar with the interior point)\n"), Int32(facet_id(facet)))
                errexit(qh, qh_ERRsingular, None, None)
        for neighbor in facet[].neighbors:
            var angle = getangle(qh, facet[].normal, neighbor[].normal)
            if angle < minangle:
                minangle = angle
        facet = facet[].next
    if minangle < qh_MAXnarrow and not qh[].NOnarrow:
        var diff = 1.0 + minangle
        qh[].NARROWhull = True
        option(qh, "_narrow-hull", r=diff)
        if minangle < qh_WARNnarrow and not qh[].RERUN and qh[].PRINTprecision:
            printhelp_narrowhull(qh, ferr(qh), minangle)
    zval_(qh, Zprocessed) = qh[].hull_dim + 1
    checkpolygon(qh, qh[].facet_list)
    checkconvex(qh, qh[].facet_list, DATAfault)
    if qh[].IStracing >= 1:
        fprintf(qh, 8105, ferr(qh).address, cformat("qh_initialhull: simplex constructed\n"))

def initialvertices(qh: Ref[QhT], dim: Int32, maxpoints: Set[Float64], points: Ref[Float64], numpoints: Int32) raises QhullFailure -> Set[Vertex]:
    """qh_initialvertices: a temporary set of dim+1 vertices of a maximal simplex, in descending order."""
    var nearzero = CBool(False)
    var vertices = set_temp[Vertex](qh, dim + 1)
    var simplex = set_temp[Float64](qh, dim + 1)
    if qh[].ALLpoints:
        maxsimplex(qh, dim, None, points, numpoints, simplex)
    elif qh[].RANDOMoutside:
        while set_size(qh, simplex) != dim + 1:
            var randr = random_int(qh)
            randr = randr / (RANDOM_MAX + 1)
            randr = floor(Float64(qh[].num_points) * randr)
            var idx = Int32(randr)
            while set_in(simplex, point_(qh, idx)):
                idx += 1
                idx = idx if idx < qh[].num_points else 0
            set_append(qh, simplex, point_(qh, idx))
    elif qh[].hull_dim >= qh_INITIALmax:
        var tested = set_temp[Float64](qh, dim + 1)
        set_append(qh, simplex, maxpoints[0])
        set_append(qh, simplex, maxpoints[1])
        maxsimplex(qh, min(qh_INITIALsearch, dim), maxpoints, points, numpoints, simplex)
        var k = set_size(qh, simplex)
        var point_n = set_size(qh, maxpoints)
        for point_i in range(Int(point_n)):
            var pt = maxpoints[Int(Int32(point_i))]
            if k >= dim:
                break
            if (point_i & 1) != 0:
                if not set_in(simplex, pt) and not set_in(tested, pt):
                    _ = detsimplex(qh, pt, simplex, k, nearzero)
                    if Bool(nearzero):
                        set_append(qh, tested, pt)
                    else:
                        set_append(qh, simplex, pt)
                        k += 1
        point_n = set_size(qh, maxpoints)
        for point_i in range(Int(point_n)):
            var pt = maxpoints[Int(Int32(point_i))]
            if k >= dim:
                break
            if (point_i & 1) == 0:
                if not set_in(simplex, pt) and not set_in(tested, pt):
                    _ = detsimplex(qh, pt, simplex, k, nearzero)
                    if Bool(nearzero):
                        set_append(qh, tested, pt)
                    else:
                        set_append(qh, simplex, pt)
                        k += 1
        point_n = set_size(qh, maxpoints)
        for point_i in range(Int(point_n)):
            var pt = maxpoints[Int(Int32(point_i))]
            if set_in(simplex, pt) or set_in(tested, pt):
                maxpoints[Int(Int32(point_i))] = None
        set_compact(qh, maxpoints)
        var idx = Int32(0)
        while k < dim:
            var pt = point_(qh, idx)
            idx += 1
            if not pt:
                break
            if not set_in(simplex, pt) and not set_in(tested, pt):
                _ = detsimplex(qh, pt, simplex, k, nearzero)
                if not nearzero:
                    set_append(qh, simplex, pt)
                    k += 1
        set_tempfree(qh, tested)
        maxsimplex(qh, dim, maxpoints, points, numpoints, simplex)
    else:
        maxsimplex(qh, dim, maxpoints, points, numpoints, simplex)
    for pt in simplex:
        set_addnth(qh, vertices, 0, newvertex(qh, pt))
    set_tempfree(qh, simplex)
    return vertices

def makenewfacets(qh: Ref[QhT], point: Ref[Float64]) raises QhullFailure -> Ref[Vertex]:
    """qh_makenewfacets: new facets from point to the horizon of qh.visible_list; returns the apex."""
    var newfacet = Ref[Facet]()
    var newfacet2 = Ref[Facet]()
    var numnew = Int32(0)
    if qh[].CHECKfrequently:
        checkdelridge(qh)
    qh[].newfacet_list = qh[].facet_tail
    qh[].newvertex_list = qh[].vertex_tail
    var apex = newvertex(qh, point)
    appendvertex(qh, apex)
    qh[].visit_id = qh[].visit_id + 1
    var visible = qh[].visible_list
    while visible and visible[].has(Facet.VISIBLE):
        for neighbor in visible[].neighbors:
            neighbor[].put(Facet.SEEN, False)
        if visible[].ridges:
            visible[].visitid = qh[].visit_id
            newfacet2 = makenew_nonsimplicial(qh, visible, apex, numnew)
        if visible[].has(Facet.SIMPLICIAL):
            newfacet = makenew_simplicial(qh, visible, apex, numnew)
        if not qh[].NEWtentative:
            if newfacet2:
                newfacet = newfacet2
            if newfacet:
                visible[].f = newfacet
            else:
                zinc_(qh, Zinsidevisible)
            if visible[].ridges:
                visible[].ridges[0] = None
            visible[].neighbors[0] = None
        visible = visible[].next
    if not qh[].NEWtentative:
        qh[].NEWfacets = True
    if tracing(qh, 1):
        fprintf(qh, 1032, ferr(qh).address, cformat("qh_makenewfacets: created %d new facets f%d..f%d from point p%d to horizon\n"), Int32(numnew), Int32(qh[].first_newfacet), Int32(Int64(qh[].facet_id) - 1), Int32(pointid(qh, point)))
    if qh[].IStracing >= 4:
        printfacetlist(qh, qh[].newfacet_list, None, ALL)
    return apex

def isvertex(point: Ref[Float64], vertices: Set[Vertex]) -> Ref[Vertex]:
    """qh_isvertex: the vertex of vertices at point, or NULL."""
    for vertex in vertices:
        if vertex[].point == point:
            return vertex
    return None

def matchdupridge(qh: Ref[QhT], atfacet: Ref[Facet], atskip: Int32, hashsize: Int32, mut hashcount: Int32) raises QhullFailure -> Float64:
    """qh_matchdupridge: match the duplicate ridges at atfacet/atskip (the best or furthest-apart pairs)."""
    var same = CBool(False)
    var skip = Int32(0)
    var low = Float64(0)
    var high = Float64(0)
    var isduplicate = False
    var maxmatch = Ref[Facet]()
    var maxmatch2 = Ref[Facet]()
    var goodmatch = Ref[Facet]()
    var goodmatch2 = Ref[Facet]()
    var nextskip: Int32 = 0
    var maxskip: Int32 = 0
    var maxskip2: Int32 = 0
    var goodskip: Int32 = 0
    var goodskip2: Int32 = 0
    var maxdist = -REALmax
    var maxdist2 = 0.0
    var gooddist = 0.0
    var maxgood = WIDE_DUPRIDGE * (qh[].ONEmerge + qh[].DISTround)
    var hash = gethash(qh, hashsize, atfacet[].vertices, qh[].hull_dim, 1,
                       atfacet[].vertices[Int(atskip)])
    if tracing(qh, 2):
        fprintf(qh, 2046, ferr(qh).address, cformat("qh_matchdupridge: find dupridge matches for f%d skip %d hash %d hashcount %d\n"), Int32(facet_id(atfacet)), Int32(atskip), Int32(hash), Int32(hashcount))
    var scan: Int32 = 0
    for makematch in range(2):
        qh[].visit_id = qh[].visit_id + 1
        var newfacet = atfacet
        var newskip = atskip
        while newfacet:
            zinc_(qh, Zhashlookup)
            var nextfacet = Ref[Facet]()
            newfacet[].visitid = qh[].visit_id
            scan = hash
            while True:
                var facet = qh[].hash_table[Int(scan)]
                if not facet:
                    break
                if facet[].has(Facet.DUPRIDGE) and facet[].visitid != qh[].visit_id:
                    zinc_(qh, Zhashtests)
                    if matchvertices(qh, 1, newfacet[].vertices, newskip, facet[].vertices,
                                     skip, same):
                        if newfacet[].vertices[Int(newskip)] == facet[].vertices[Int(skip)]:
                            if tracing(qh, 3):
                                fprintf(qh, 3053, ferr(qh).address, cformat("qh_matchdupridge: duplicate ridge due to duplicate facets (f%d skip %d and f%d skip %d) previously reported as QH7084.  Maximize dupdist to force vertex merge\n"), Int32(facet_id(newfacet)), Int32(newskip), Int32(facet_id(facet)), Int32(skip))
                            isduplicate = True
                        var ismatch = Bool(same) == (
                            newfacet[].has(Facet.TOPORIENT) != facet[].has(Facet.TOPORIENT))
                        if facet[].neighbors[Int(skip)] != DUPLICATE_RIDGE:
                            if makematch == 0:
                                fprintf(qh, 6155, ferr(qh).address, cformat("qhull topology error (qh_matchdupridge): missing qh_DUPLICATEridge at f%d skip %d for new f%d skip %d hash %d ismatch %d.  Set by qh_matchneighbor\n"), Int32(facet_id(facet)), Int32(skip), Int32(facet_id(newfacet)), Int32(newskip), Int32(hash), Int32(ismatch))
                                errexit2(qh, qh_ERRtopology, facet, newfacet)
                        elif not ismatch:
                            nextfacet = facet
                            nextskip = skip
                        elif newfacet[].neighbors[Int(newskip)] == DUPLICATE_RIDGE:
                            if makematch != 0:
                                if newfacet[].has(Facet.TRICOPLANAR):
                                    facet[].neighbors[Int(skip)] = newfacet
                                    newfacet[].neighbors[Int(newskip)] = facet
                                    hashcount = hashcount - 2
                                    if tracing(qh, 2):
                                        fprintf(qh, 2075, ferr(qh).address, cformat("qh_matchdupridge: allow tricoplanar dupridge for new f%d skip %d and f%d skip %d\n"), Int32(facet_id(newfacet)), Int32(newskip), Int32(facet_id(facet)), Int32(skip))
                                elif goodmatch and goodmatch2:
                                    goodmatch2[].neighbors[Int(goodskip2)] = MERGE_RIDGE
                                    facet[].neighbors[Int(skip)] = newfacet
                                    newfacet[].neighbors[Int(newskip)] = facet
                                    hashcount = hashcount - 2
                                    if tracing(qh, 2):
                                        fprintf(qh, 2105, ferr(qh).address, cformat("qh_matchdupridge: make good forced merge of dupridge f%d skip %d into f%d skip %d, keep new f%d skip %d and f%d skip %d, dist %4.4g\n"), Int32(facet_id(goodmatch)), Int32(goodskip), Int32(facet_id(goodmatch2)), Int32(goodskip2), Int32(facet_id(newfacet)), Int32(newskip), Int32(facet_id(facet)), Int32(skip), Float64(gooddist))
                                    goodmatch2 = None
                                else:
                                    facet[].neighbors[Int(skip)] = newfacet
                                    newfacet[].neighbors[Int(newskip)] = MERGE_RIDGE
                                    hashcount = hashcount - 2
                                    if tracing(qh, 3):
                                        fprintf(qh, 3073, ferr(qh).address, cformat("qh_matchdupridge: make forced merge of dupridge for new f%d skip %d and f%d skip %d, maxdist %4.4g in qh_forcedmerges\n"), Int32(facet_id(newfacet)), Int32(newskip), Int32(facet_id(facet)), Int32(skip), Float64(maxdist2))
                            else:
                                if not facet[].normal:
                                    setfacetplane(qh, facet)
                                if not newfacet[].normal:
                                    setfacetplane(qh, newfacet)
                                var dupdist = getdistance(qh, facet, newfacet, low, high)
                                var dupdist2 = getdistance(qh, newfacet, facet, low, high)
                                var fflip = facet[].has(Facet.FLIPPED)
                                var nflip = newfacet[].has(Facet.FLIPPED)
                                if isduplicate:
                                    goodmatch = None
                                    if dupdist2 < dupdist:
                                        dupdist = dupdist2
                                    maxdist = dupdist
                                    maxdist2 = REALmax / 2
                                    maxmatch = facet
                                    maxskip = skip
                                    maxmatch2 = newfacet
                                    maxskip2 = newskip
                                    break
                                elif fflip and not nflip and dupdist < maxgood:
                                    if not goodmatch or not goodmatch[].has(Facet.FLIPPED) or dupdist < gooddist:
                                        goodmatch = facet
                                        goodskip = skip
                                        goodmatch2 = newfacet
                                        goodskip2 = newskip
                                        gooddist = dupdist
                                        if tracing(qh, 3):
                                            fprintf(qh, 3070, ferr(qh).address, cformat("qh_matchdupridge: try good dupridge flipped f%d skip %d into new f%d skip %d at dist %2.2g otherdist %2.2g\n"), Int32(facet_id(goodmatch)), Int32(goodskip), Int32(facet_id(goodmatch2)), Int32(goodskip2), Float64(gooddist), Float64(dupdist2))
                                elif nflip and not fflip and dupdist2 < maxgood:
                                    if not goodmatch or not goodmatch[].has(Facet.FLIPPED) or dupdist2 < gooddist:
                                        goodmatch = newfacet
                                        goodskip = newskip
                                        goodmatch2 = facet
                                        goodskip2 = skip
                                        gooddist = dupdist2
                                        if tracing(qh, 3):
                                            fprintf(qh, 3071, ferr(qh).address, cformat("qh_matchdupridge: try good dupridge flipped new f%d skip %d into f%d skip %d at dist %2.2g otherdist %2.2g\n"), Int32(facet_id(goodmatch)), Int32(goodskip), Int32(facet_id(goodmatch2)), Int32(goodskip2), Float64(gooddist), Float64(dupdist))
                                elif dupdist < maxgood and (not nflip or fflip):
                                    if not goodmatch or (not goodmatch[].has(Facet.FLIPPED)
                                                         and dupdist < gooddist):
                                        goodmatch = facet
                                        goodskip = skip
                                        goodmatch2 = newfacet
                                        goodskip2 = newskip
                                        gooddist = dupdist
                                        if tracing(qh, 3):
                                            fprintf(qh, 3072, ferr(qh).address, cformat("qh_matchdupridge: try good dupridge f%d skip %d into new f%d skip %d at dist %2.2g otherdist %2.2g\n"), Int32(facet_id(goodmatch)), Int32(goodskip), Int32(facet_id(goodmatch2)), Int32(goodskip2), Float64(gooddist), Float64(dupdist2))
                                elif dupdist2 < maxgood and (not fflip or nflip):
                                    if not goodmatch or (not goodmatch[].has(Facet.FLIPPED)
                                                         and dupdist2 < gooddist):
                                        goodmatch = newfacet
                                        goodskip = newskip
                                        goodmatch2 = facet
                                        goodskip2 = skip
                                        gooddist = dupdist2
                                        if tracing(qh, 3):
                                            fprintf(qh, 3018, ferr(qh).address, cformat("qh_matchdupridge: try good dupridge new f%d skip %d into f%d skip %d at dist %2.2g otherdist %2.2g\n"), Int32(facet_id(goodmatch)), Int32(goodskip), Int32(facet_id(goodmatch2)), Int32(goodskip2), Float64(gooddist), Float64(dupdist))
                                elif not goodmatch:
                                    if not nflip or fflip:
                                        if dupdist2 < dupdist:
                                            dupdist = dupdist2
                                    if dupdist > maxdist:
                                        maxdist2 = maxdist
                                        maxdist = dupdist
                                        maxmatch = facet
                                        maxskip = skip
                                        maxmatch2 = newfacet
                                        maxskip2 = newskip
                                        if tracing(qh, 3):
                                            fprintf(qh, 3055, ferr(qh).address, cformat("qh_matchdupridge: try furthest dupridge f%d skip %d new f%d skip %d at dist %2.2g\n"), Int32(facet_id(maxmatch)), Int32(maxskip), Int32(facet_id(maxmatch2)), Int32(maxskip2), Float64(maxdist))
                                    elif dupdist > maxdist2:
                                        maxdist2 = dupdist
                scan += 1
                if scan >= hashsize:
                    scan = 0
            if makematch != 0 and newfacet[].neighbors[Int(newskip)] == DUPLICATE_RIDGE:
                fprintf(qh, 6156, ferr(qh).address, cformat("qhull internal error (qh_matchdupridge): no MERGEridge match for dupridge new f%d skip %d at hash %d..%d\n"), Int32(facet_id(newfacet)), Int32(newskip), Int32(hash), Int32(scan))
                errexit(qh, qh_ERRqhull, newfacet, None)
            newfacet = nextfacet
            newskip = nextskip
        if makematch == 0:
            if not maxmatch and not goodmatch:
                fprintf(qh, 6157, ferr(qh).address, cformat("qhull internal error (qh_matchdupridge): no maximum or good match for dupridge new f%d skip %d at hash %d..%d\n"), Int32(facet_id(atfacet)), Int32(atskip), Int32(hash), Int32(scan))
                errexit(qh, qh_ERRqhull, atfacet, None)
            if goodmatch:
                goodmatch[].neighbors[Int(goodskip)] = goodmatch2
                goodmatch2[].neighbors[Int(goodskip2)] = goodmatch
                hashcount = hashcount - 2
                if goodmatch[].has(Facet.FLIPPED):
                    if not goodmatch2[].has(Facet.FLIPPED):
                        zinc_(qh, Zflipridge)
                    else:
                        zinc_(qh, Zflipridge2)
            else:
                maxmatch[].neighbors[Int(maxskip)] = maxmatch2
                maxmatch2[].neighbors[Int(maxskip2)] = maxmatch
                hashcount = hashcount - 2
                zinc_(qh, Zmultiridge)
                if qh[].IStracing != 0:  # trace0
                    fprintf(qh, 25, ferr(qh).address, cformat("qh_matchdupridge: keep dupridge f%d skip %d and f%d skip %d, dist %4.4g\n"), Int32(facet_id(maxmatch2)), Int32(maxskip2), Int32(facet_id(maxmatch)), Int32(maxskip), Float64(maxdist))
    if goodmatch:
        return gooddist
    return maxdist2

def nearcoplanar(qh: Ref[QhT]) raises QhullFailure:
    """qh_nearcoplanar: drop the coplanar points that 'Qc'/'Qi' do not keep."""
    var facet: Ref[Facet]
    if not qh[].KEEPcoplanar and not qh[].KEEPinside:
        facet = qh[].facet_list
        while facet and facet[].next:
            if facet[].coplanarset:
                set_free(qh, facet[].coplanarset)
            facet = facet[].next
    elif not qh[].KEEPcoplanar or not qh[].KEEPinside:
        var innerplane = Float64(0)
        var dist: Float64 = 0
        outerinner(qh, None, None, maybe(innerplane))
        if qh[].JOGGLEmax < REALmax / 2:
            innerplane -= qh[].JOGGLEmax * sqrt(Float64(qh[].hull_dim))
        var numpart: Int32 = 0
        facet = qh[].facet_list
        while facet and facet[].next:
            if facet[].coplanarset:
                var pp = facet[].coplanarset.first()
                while pp and pp[]:
                    var point = pp[]
                    numpart += 1
                    dist = distplane_value(qh, point, facet)
                    if dist < innerplane:
                        if not qh[].KEEPinside:
                            pp[] = None
                    elif not qh[].KEEPcoplanar:
                        pp[] = None
                    pp += 1
                set_compact(qh, facet[].coplanarset)
            facet = facet[].next
        zadd_(qh, Zcheckpart, numpart)

def newhashtable(qh: Ref[QhT], newsize: Int32) raises QhullFailure -> Int32:
    """qh_newhashtable: a zeroed qh.hash_table of an odd size not divisible by 3 or 5; returns its size."""
    var size = ((newsize + 1) * HASH_FACTOR) | 1
    while True:
        if newsize < 0 or size < 0:
            fprintf(qh, 6236, qh[].qhmem.ferr.address, cformat("qhull error (qh_newhashtable): negative request (%d) or size (%d).  Did int overflow due to high-D?\n"), Int32(newsize), Int32(size))
            errexit(qh, qh_ERRmem, None, None)
        if (size % 3) != 0 and (size % 5) != 0:
            break
        size += 2
    qh[].hash_table = set_new[Facet](qh, size)
    set_zero(qh, qh[].hash_table, 0, size)
    return size

def newvertex(qh: Ref[QhT], point: Ref[Float64]) raises QhullFailure -> Ref[Vertex]:
    """qh_newvertex: a new vertex at point."""
    zinc_(qh, Ztotvertices)
    var vertex = mem_alloc[Vertex](qh, Int32(VERTEX_SIZE))
    clear(vertex)
    if qh[].vertex_id == UINT_MAX:
        mem_free(qh, vertex, Int32(VERTEX_SIZE))
        fprintf(qh, 6159, ferr(qh).address, cformat("qhull error: 2^32 or more vertices.  vertexT.id field overflows.  Vertices would not be sorted correctly.\n"))
        errexit(qh, qh_ERRother, None, None)
    if qh[].vertex_id == qh[].tracevertex_id:
        qh[].tracevertex = vertex
    var id = qh[].vertex_id
    qh[].vertex_id = id + 1
    vertex[].id = id
    vertex[].point = point
    if tracing(qh, 4):
        fprintf(qh, 4060, ferr(qh).address, cformat("qh_newvertex: vertex p%d(v%d) created\n"), Int32(pointid(qh, vertex[].point)), Int32(vertex_id(vertex)))
    return vertex

def nextfacet2d(facet: Ref[Facet], mut nextvertexp: Ref[Vertex]) -> Ref[Facet]:
    """qh_nextfacet2d: the next facet and vertex of a 2-d facet in qh_ORIENTclock order."""
    var nextfacet: Ref[Facet]
    if facet[].has(Facet.TOPORIENT) != ORIENT_CLOCK:
        nextvertexp = facet[].vertices[0]
        nextfacet = facet[].neighbors[0]
    else:
        nextvertexp = facet[].vertices[1]
        nextfacet = facet[].neighbors[1]
    return nextfacet

def nextridge3d(atridge: Ref[Ridge], facet: Ref[Facet], vertexp: Maybe[Ref[Vertex]]) -> Ref[Ridge]:
    """qh_nextridge3d: the next ridge and vertex of a 3-d facet in qh_ORIENTclock order."""
    var atvertex: Ref[Vertex]
    if (atridge[].top == facet) != ORIENT_CLOCK:
        atvertex = atridge[].vertices[1]
    else:
        atvertex = atridge[].vertices[0]
    for ridge in facet[].ridges:
        if ridge == atridge:
            continue
        var vertex: Ref[Vertex]
        var othervertex: Ref[Vertex]
        if (ridge[].top == facet) != ORIENT_CLOCK:
            othervertex = ridge[].vertices[1]
            vertex = ridge[].vertices[0]
        else:
            vertex = ridge[].vertices[1]
            othervertex = ridge[].vertices[0]
        if vertex == atvertex:
            if vertexp:
                vertexp.value()[] = othervertex
            return ridge
    return None

def opposite_vertex(qh: Ref[QhT], facet_a: Ref[Facet], neighbor: Ref[Facet]) raises QhullFailure -> Ref[Vertex]:
    """qh_opposite_vertex: the vertex of simplicial facet_a opposite to neighbor."""
    var opposite = Ref[Vertex]()
    if facet_a[].has(Facet.SIMPLICIAL):
        var neighbors = facet_a[].neighbors
        var facet_n = set_size(qh, neighbors)
        for facet_i in range(Int(facet_n)):
            if neighbors[Int(Int32(facet_i))] == neighbor:
                opposite = facet_a[].vertices[Int(Int32(facet_i))]
                break
    if not opposite:
        fprintf(qh, 6396, ferr(qh).address, cformat("qhull internal error (qh_opposite_vertex): opposite vertex in facet f%d to neighbor f%d is not defined.  Either is facet is not simplicial or neighbor not found\n"), Int32(facet_id(facet_a)), Int32(facet_id(neighbor)))
        errexit2(qh, qh_ERRqhull, facet_a, neighbor)
    return opposite

def outcoplanar(qh: Ref[QhT]) raises QhullFailure:
    """qh_outcoplanar: move the outside sets to the coplanar sets (qh.NARROWhull)."""
    var dist: Float64
    if tracing(qh, 1):
        fprintf(qh, 1033, ferr(qh).address, cformat("qh_outcoplanar: move outsideset to coplanarset for qh->NARROWhull\n"))
    var facet = qh[].facet_list
    while facet and facet[].next:
        for point in facet[].outsideset:
            qh[].num_outside = qh[].num_outside - 1
            if qh[].KEEPcoplanar or qh[].KEEPnearinside:
                dist = distplane_value(qh, point, facet)
                zinc_(qh, Zpartition)
                partitioncoplanar(qh, point, facet, dist, Bool(qh[].findbestnew))
        set_free(qh, facet[].outsideset)
        facet = facet[].next

def point_(qh: Ref[QhT], id_in: Int32) raises QhullFailure -> Ref[Float64]:
    """qh_point: the point with id, or NULL."""
    var id = id_in
    if id < 0:
        return None
    if id < qh[].num_points:
        return qh[].first_point + Int(id) * Int(qh[].hull_dim)
    id -= qh[].num_points
    if id < set_size(qh, qh[].other_points):
        return qh[].other_points[Int(id)]
    return None

def point_add[T: AnyType](qh: Ref[QhT], set: Set[T], point: Ref[Float64], elem_: Ref[T]) raises QhullFailure:
    """qh_point_add: set[pointid(point)] = elem_."""
    var size = set.size()
    var id = Int32(pointid(qh, point))
    if id < 0:
        fprintf(qh, 7067, ferr(qh).address, cformat("qhull internal warning (point_add): unknown point %p id %d\n"), point.address, Int32(id))
    elif id >= size:
        fprintf(qh, 6160, ferr(qh).address, cformat("qhull internal error (point_add): point p%d is out of bounds(%d)\n"), Int32(id), Int32(size))
        errexit(qh, qh_ERRqhull, None, None)
    else:
        set[Int(id)] = elem_

def pointfacet(qh: Ref[QhT]) raises QhullFailure -> Set[Facet]:
    """qh_pointfacet: a temporary set of the facet of each point (by point id), NULL if none."""
    var numpoints = qh[].num_points + set_size(qh, qh[].other_points)
    var facets = set_temp[Facet](qh, numpoints)
    set_zero(qh, facets, 0, numpoints)
    qh[].vertex_visit = qh[].vertex_visit + 1
    var facet = qh[].facet_list
    while facet and facet[].next:
        for vertex in facet[].vertices:
            if vertex[].visitid != qh[].vertex_visit:
                vertex[].visitid = qh[].vertex_visit
                point_add(qh, facets, vertex[].point, facet)
        for point in facet[].coplanarset:
            point_add(qh, facets, point, facet)
        for point in facet[].outsideset:
            point_add(qh, facets, point, facet)
        facet = facet[].next
    return facets

def pointvertex(qh: Ref[QhT]) raises QhullFailure -> Set[Vertex]:
    """qh_pointvertex: a temporary set of the vertex of each point (by point id), NULL if none."""
    var numpoints = qh[].num_points + set_size(qh, qh[].other_points)
    var vertices = set_temp[Vertex](qh, numpoints)
    set_zero(qh, vertices, 0, numpoints)
    var vertex = qh[].vertex_list
    while vertex and vertex[].next:
        point_add(qh, vertices, vertex[].point, vertex)
        vertex = vertex[].next
    return vertices

def prependfacet(qh: Ref[QhT], facet: Ref[Facet], mut facetlist: Ref[Facet]) raises QhullFailure:
    """qh_prependfacet: link facet before *facetlist (qh.facet_tail if NULL) and make it the new *facetlist."""
    if tracing(qh, 4):
        fprintf(qh, 4061, ferr(qh).address, cformat("qh_prependfacet: prepend f%d before f%d\n"), Int32(facet_id(facet)), Int32(getid_(facetlist)))
    if not facetlist:
        facetlist = qh[].facet_tail
    var list = facetlist
    var prevfacet = list[].previous
    facet[].previous = prevfacet
    if prevfacet:
        prevfacet[].next = facet
    list[].previous = facet
    facet[].next = facetlist
    if qh[].facet_list == list:
        qh[].facet_list = facet
    if qh[].facet_next == list:
        qh[].facet_next = facet
    facetlist = facet
    qh[].num_facets = qh[].num_facets + 1

def printhashtable(qh: Ref[QhT], fp: Ref[NoneType]) raises QhullFailure:
    """qh_printhashtable: print the facets of qh.hash_table with unmatched neighbors."""
    var table = qh[].hash_table
    var facet_n = set_size(qh, table)
    for facet_i in range(Int(facet_n)):
        var facet = table[Int(Int32(facet_i))]
        if not facet:
            continue
        var neighbors = facet[].neighbors
        var neighbor_n = set_size(qh, neighbors)
        var neighbor_i: Int32 = 0
        while neighbor_i < neighbor_n:
            var neighbor = neighbors[Int(neighbor_i)]
            if not neighbor or neighbor == MERGE_RIDGE or neighbor == DUPLICATE_RIDGE:
                break
            neighbor_i += 1
        if neighbor_i == neighbor_n:
            continue
        fprintf(qh, 9283, fp.address, cformat("hash %d f%d "), Int32(facet_i), Int32(facet_id(facet)))
        for vertex in facet[].vertices:
            fprintf(qh, 9284, fp.address, cformat("v%d "), Int32(vertex_id(vertex)))
        fprintf(qh, 9285, fp.address, cformat("\n neighbors:"))
        neighbors = facet[].neighbors
        neighbor_n = set_size(qh, neighbors)
        for k in range(Int(neighbor_n)):
            var neighbor = neighbors[Int(Int32(k))]
            var id: Int64
            if neighbor == MERGE_RIDGE:
                id = -3
            elif neighbor == DUPLICATE_RIDGE:
                id = -2
            else:
                id = getid_(neighbor)
            fprintf(qh, 9286, fp.address, cformat(" %d"), Int32(id))
        fprintf(qh, 9287, fp.address, cformat("\n"))

def printlists(qh: Ref[QhT]) raises QhullFailure:
    """qh_printlists: print the facet and vertex lists."""
    var count: Int32 = 0
    fprintf(qh, 3062, ferr(qh).address, cformat("qh_printlists: max_outside %2.2g all facets:"), Float64(qh[].max_outside))
    var facet = qh[].facet_list
    while facet and facet[].next:
        count += 1
        if count % 100 == 0:
            fprintf(qh, 8109, ferr(qh).address, cformat("\n     "))
        fprintf(qh, 8110, ferr(qh).address, cformat(" %d"), Int32(facet_id(facet)))
        facet = facet[].next
    fprintf(qh, 8111, ferr(qh).address, cformat("\n  qh.visible_list f%d, newfacet_list f%d, facet_next f%d for qh_addpoint\n  qh.newvertex_list v%d all vertices:"), Int32(getid_(qh[].visible_list)), Int32(getid_(qh[].newfacet_list)), Int32(getid_(qh[].facet_next)), Int32(vgetid_(qh[].newvertex_list)))
    count = 0
    var vertex = qh[].vertex_list
    while vertex and vertex[].next:
        count += 1
        if count % 100 == 0:
            fprintf(qh, 8112, ferr(qh).address, cformat("\n     "))
        fprintf(qh, 8113, ferr(qh).address, cformat(" %d"), Int32(vertex_id(vertex)))
        vertex = vertex[].next
    fprintf(qh, 8114, ferr(qh).address, cformat("\n"))

def replacefacetvertex(qh: Ref[QhT], facet: Ref[Facet], oldvertex: Ref[Vertex], newvertex: Ref[Vertex]) raises QhullFailure:
    """qh_replacefacetvertex: replace oldvertex by newvertex in simplicial facet, keeping vertices sorted."""
    var old_i: Int32 = -1
    var new_i: Int32 = -1
    if tracing(qh, 3):
        fprintf(qh, 3038, ferr(qh).address, cformat("qh_replacefacetvertex: replace v%d with v%d in f%d\n"), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)), Int32(facet_id(facet)))
    if not facet[].has(Facet.SIMPLICIAL):
        fprintf(qh, 6283, ferr(qh).address, cformat("qhull internal error (qh_replacefacetvertex): f%d is not simplicial\n"), Int32(facet_id(facet)))
        errexit(qh, qh_ERRqhull, facet, None)
    var vertices = facet[].vertices
    var vertex_n = set_size(qh, vertices)
    for k in range(Int(vertex_n)):
        var vertex_i = Int32(k)
        var vertex = vertices[Int(vertex_i)]
        if new_i == -1 and vertex[].id < newvertex[].id:
            new_i = vertex_i
        elif vertex[].id == newvertex[].id:
            fprintf(qh, 6281, ferr(qh).address, cformat("qhull internal error (qh_replacefacetvertex): f%d already contains new v%d\n"), Int32(facet_id(facet)), Int32(vertex_id(newvertex)))
            errexit(qh, qh_ERRqhull, facet, None)
        if vertex[].id == oldvertex[].id:
            old_i = vertex_i
    if old_i == -1:
        fprintf(qh, 6282, ferr(qh).address, cformat("qhull internal error (qh_replacefacetvertex): f%d does not contain old v%d\n"), Int32(facet_id(facet)), Int32(vertex_id(oldvertex)))
        errexit(qh, qh_ERRqhull, facet, None)
    if new_i == -1:
        new_i = vertex_n
    if old_i < new_i:
        new_i -= 1
    if (old_i & 1) != (new_i & 1):
        facet[].put(Facet.TOPORIENT, not facet[].has(Facet.TOPORIENT))
    _ = set_delnthsorted(qh, facet[].vertices, old_i)
    set_addnth(qh, facet[].vertices, new_i, newvertex)
    var neighbor = facet[].neighbors[Int(old_i)]
    _ = set_delnthsorted(qh, facet[].neighbors, old_i)
    set_addnth(qh, facet[].neighbors, new_i, neighbor)

def resetlists(qh: Ref[QhT], stats: Bool, reset_visible: Bool) raises QhullFailure:
    """qh_resetlists: clear qh.newvertex_list, qh.newfacet_list and (if reset_visible) qh.visible_list."""
    var totnew: Int32 = 0
    var totver: Int32 = 0
    if tracing(qh, 2):
        fprintf(qh, 2066, ferr(qh).address, cformat("qh_resetlists: reset newvertex_list v%d, newfacet_list f%d, visible_list f%d, facet_list f%d next f%d vertex_list v%d -- NEWfacets? %d, NEWtentative? %d, stats? %d\n"), Int32(vgetid_(qh[].newvertex_list)), Int32(getid_(qh[].newfacet_list)), Int32(getid_(qh[].visible_list)), Int32(getid_(qh[].facet_list)), Int32(getid_(qh[].facet_next)), Int32(vgetid_(qh[].vertex_list)), Int32(qh[].NEWfacets.value), Int32(qh[].NEWtentative.value), Int32(stats))
    var vertex: Ref[Vertex]
    var newfacet: Ref[Facet]
    if stats:
        vertex = qh[].newvertex_list
        while vertex and vertex[].next:
            totver += 1
            vertex = vertex[].next
        newfacet = qh[].newfacet_list
        while newfacet and newfacet[].next:
            totnew += 1
            newfacet = newfacet[].next
        zadd_(qh, Zvisvertextot, totver)
        zmax_(qh, Zvisvertexmax, totver)
        zadd_(qh, Znewfacettot, totnew)
        zmax_(qh, Znewfacetmax, totnew)
    vertex = qh[].newvertex_list
    while vertex and vertex[].next:
        vertex[].put(Vertex.NEWFACET, False)
        vertex = vertex[].next
    qh[].newvertex_list = None
    qh[].first_newfacet = 0
    newfacet = qh[].newfacet_list
    while newfacet and newfacet[].next:
        newfacet[].put(Facet.NEWFACET, False)
        newfacet[].put(Facet.DUPRIDGE, False)
        newfacet = newfacet[].next
    qh[].newfacet_list = None
    if reset_visible:
        var visible = qh[].visible_list
        while visible and visible[].has(Facet.VISIBLE):
            visible[].f = None
            visible[].put(Facet.VISIBLE, False)
            visible = visible[].next
        qh[].num_visible = 0
    qh[].visible_list = None
    qh[].NEWfacets = False
    qh[].NEWtentative = False

def setvoronoi_all(qh: Ref[QhT]) raises QhullFailure:
    """qh_setvoronoi_all: the Voronoi centers of all facets."""
    clearcenters(qh, AS_VORONOI)
    vertexneighbors(qh)
    var facet = qh[].facet_list
    while facet and facet[].next:
        if (not facet[].normal or not facet[].has(Facet.UPPERDELAUNAY)
                or qh[].UPPERdelaunay):
            if not facet[].center:
                facet[].center = facetcenter(qh, facet[].vertices)
        facet = facet[].next

def triangulate(qh: Ref[QhT]) raises QhullFailure:
    """qh_triangulate: triangulate the non-simplicial facets of qh.facet_list into tricoplanar facets."""
    var nextfacet: Ref[Facet]
    var orig_neighbor = Ref[Facet]()
    var triangulated_facet_list = Ref[Facet]()
    var triangulated_vertex_list = Ref[Vertex]()
    var onlygood = Bool(qh[].ONLYgood)
    if qh[].hasTriangulation:
        return
    if tracing(qh, 1):
        fprintf(qh, 1034, ferr(qh).address, cformat("qh_triangulate: triangulate non-simplicial facets\n"))
    if qh[].hull_dim == 2:
        return
    if qh[].VORONOI:
        clearcenters(qh, AS_VORONOI)
        vertexneighbors(qh)
    qh[].ONLYgood = False
    qh[].visit_id = qh[].visit_id + 1
    initmergesets(qh)
    qh[].newvertex_list = qh[].vertex_tail
    var facet = qh[].facet_list
    while facet and facet[].next:
        nextfacet = facet[].next
        if facet[].has(Facet.VISIBLE) or facet[].has(Facet.SIMPLICIAL):
            facet = nextfacet
            continue
        if not triangulated_facet_list:
            triangulated_facet_list = facet
        triangulate_facet(qh, facet, triangulated_vertex_list)
        facet = nextfacet
    if tracing(qh, 2):
        fprintf(qh, 2047, ferr(qh).address, cformat("qh_triangulate: delete null facets from facetlist f%d.  A null facet has the same first (apex) and second vertices\n"), Int32(getid_(triangulated_facet_list)))
    facet = triangulated_facet_list
    while facet and facet[].next:
        nextfacet = facet[].next
        if facet[].has(Facet.VISIBLE):
            facet = nextfacet
            continue
        if facet[].ridges:
            if set_size(qh, facet[].ridges) > 0:
                fprintf(qh, 6161, ferr(qh).address, cformat("qhull internal error (qh_triangulate): ridges still defined for f%d\n"), Int32(facet_id(facet)))
                errexit(qh, qh_ERRqhull, facet, None)
            set_free(qh, facet[].ridges)
        if facet[].vertices[0] == facet[].vertices[1]:
            zinc_(qh, Ztrinull)
            triangulate_null(qh, facet)
        facet = nextfacet
    if tracing(qh, 2):
        fprintf(qh, 2048, ferr(qh).address, cformat("qh_triangulate: delete %d or more mirrored facets.  Mirrored facets have the same vertices due to a null facet\n"), Int32(set_size(qh, qh[].degen_mergeset)))
    qh[].visible_list = qh[].facet_tail
    while True:
        var merge = set_dellast(qh[].degen_mergeset)
        if not merge:
            break
        var facet1 = merge[].facet1
        var facet2 = merge[].facet2
        var mergetype = merge[].mergetype
        mem_free(qh, merge, Int32(MERGE_SIZE))
        if mergetype == MRGmirror:
            zinc_(qh, Ztrimirror)
            triangulate_mirror(qh, facet1, facet2)
    freemergesets(qh)
    if tracing(qh, 2):
        fprintf(qh, 2049, ferr(qh).address, cformat("qh_triangulate: update neighbor lists for vertices from v%d\n"), Int32(vgetid_(triangulated_vertex_list)))
    qh[].newvertex_list = triangulated_vertex_list
    qh[].visible_list = None
    update_vertexneighbors(qh)
    resetlists(qh, False, False)
    if tracing(qh, 2):
        fprintf(qh, 2050, ferr(qh).address, cformat("qh_triangulate: identify degenerate tricoplanar facets from f%d\n"), Int32(getid_(triangulated_facet_list)))
    if tracing(qh, 2):
        fprintf(qh, 2051, ferr(qh).address, cformat("qh_triangulate: and replace facet->f.triowner with tricoplanar facets that own center, normal, etc.\n"))
    facet = triangulated_facet_list
    while facet and facet[].next:
        if facet[].has(Facet.TRICOPLANAR) and not facet[].has(Facet.VISIBLE):
            var neighbors = facet[].neighbors
            var neighbor_n = set_size(qh, neighbors)
            for neighbor_i in range(Int(neighbor_n)):
                var neighbor = neighbors[Int(Int32(neighbor_i))]
                if neighbor_i == 0:
                    if neighbor[].has(Facet.TRICOPLANAR):
                        orig_neighbor = neighbor[].f
                    else:
                        orig_neighbor = neighbor
                else:
                    var otherfacet: Ref[Facet]
                    if neighbor[].has(Facet.TRICOPLANAR):
                        otherfacet = neighbor[].f
                    else:
                        otherfacet = neighbor
                    if orig_neighbor == otherfacet:
                        zinc_(qh, Ztridegen)
                        facet[].put(Facet.DEGENERATE, True)
                        break
        facet = facet[].next
    if qh[].IStracing >= 4:
        printlists(qh)
    if tracing(qh, 2):
        fprintf(qh, 2052, ferr(qh).address, cformat("qh_triangulate: delete visible facets -- non-simplicial, null, and mirrored facets\n"))
    var owner = Ref[Facet]()
    var visible = Ref[Facet]()
    facet = triangulated_facet_list
    while facet and facet[].next:
        nextfacet = facet[].next
        if facet[].has(Facet.VISIBLE):
            if facet[].has(Facet.TRICOPLANAR):
                delfacet(qh, facet)
                qh[].num_visible = qh[].num_visible - 1
            else:
                if visible and not owner:
                    if tracing(qh, 2):
                        fprintf(qh, 2053, ferr(qh).address, cformat("qh_triangulate: delete f%d.  All tricoplanar facets degenerate for non-simplicial facet\n"), Int32(facet_id(visible)))
                    delfacet(qh, visible)
                    qh[].num_visible = qh[].num_visible - 1
                visible = facet
                owner = None
        elif facet[].has(Facet.TRICOPLANAR):
            if facet[].f != visible or not visible:
                fprintf(qh, 6162, ferr(qh).address, cformat("qhull internal error (qh_triangulate): tricoplanar facet f%d not owned by its visible, non-simplicial facet f%d\n"), Int32(facet_id(facet)), Int32(getid_(visible)))
                errexit2(qh, qh_ERRqhull, facet, visible)
            if owner:
                facet[].f = owner
            elif not facet[].has(Facet.DEGENERATE):
                owner = facet
                nextfacet = visible[].next
                facet[].put(Facet.KEEPCENTRUM, True)
                facet[].coplanarset = visible[].coplanarset
                facet[].outsideset = visible[].outsideset
                visible[].coplanarset = None
                visible[].outsideset = None
                if not qh[].TRInormals:
                    visible[].center = None
                    visible[].normal = None
                delfacet(qh, visible)
                qh[].num_visible = qh[].num_visible - 1
        facet[].put(Facet.DEGENERATE, False)
        facet = nextfacet
    if visible and not owner:
        if tracing(qh, 2):
            fprintf(qh, 2054, ferr(qh).address, cformat("qh_triangulate: all tricoplanar facets degenerate for last non-simplicial facet f%d\n"), Int32(facet_id(visible)))
        delfacet(qh, visible)
        qh[].num_visible = qh[].num_visible - 1
    qh[].ONLYgood = onlygood
    if qh[].CHECKfrequently:
        checkpolygon(qh, qh[].facet_list)
    qh[].hasTriangulation = True

def triangulate_facet(qh: Ref[QhT], facet_a: Ref[Facet], mut first_vertex: Ref[Vertex]) raises QhullFailure:
    """qh_triangulate_facet: triangulate a non-simplicial facet from its first (highest id) vertex."""
    var numnew = Int32(0)
    if tracing(qh, 3):
        fprintf(qh, 3020, ferr(qh).address, cformat("qh_triangulate_facet: triangulate facet f%d\n"), Int32(facet_id(facet_a)))
    qh[].first_newfacet = qh[].facet_id
    if qh[].IStracing >= 4:
        printfacet(qh, ferr(qh), facet_a)
    for neighbor in facet_a[].neighbors:
        neighbor[].put(Facet.SEEN, False)
        neighbor[].put(Facet.COPLANARHORIZON, False)
    if (qh[].CENTERtype == AS_VORONOI and not facet_a[].center
            and fabs_(facet_a[].normal[Int(qh[].hull_dim - 1)])
            >= qh[].ANGLEround * ZERO_DELAUNAY):
        facet_a[].center = facetcenter(qh, facet_a[].vertices)
    qh[].newfacet_list = qh[].facet_tail
    qh[].visible_list = qh[].facet_tail
    facet_a[].visitid = qh[].visit_id
    var apex = facet_a[].vertices[0]
    _ = makenew_nonsimplicial(qh, facet_a, apex, numnew)
    willdelete(qh, facet_a, None)
    var newfacet = qh[].newfacet_list
    while newfacet and newfacet[].next:
        newfacet[].put(Facet.TRICOPLANAR, True)
        newfacet[].f = facet_a
        newfacet[].put(Facet.DEGENERATE, False)
        newfacet[].put(Facet.UPPERDELAUNAY, facet_a[].has(Facet.UPPERDELAUNAY))
        newfacet[].put(Facet.GOOD, facet_a[].has(Facet.GOOD))
        if qh[].TRInormals:
            newfacet[].put(Facet.KEEPCENTRUM, True)
            if facet_a[].normal:
                newfacet[].normal = mem_alloc[Float64](qh, qh[].normal_size)
                _ = external_call["memcpy", UInt64](newfacet[].normal, facet_a[].normal,
                                                    UInt64(Int(qh[].normal_size)))
            if qh[].CENTERtype == AS_CENTRUM:
                newfacet[].center = getcentrum(qh, newfacet)
            elif qh[].CENTERtype == AS_VORONOI and facet_a[].center:
                newfacet[].center = mem_alloc[Float64](qh, qh[].center_size)
                _ = external_call["memcpy", UInt64](newfacet[].center, facet_a[].center,
                                                    UInt64(Int(qh[].center_size)))
        else:
            newfacet[].put(Facet.KEEPCENTRUM, False)
            newfacet[].normal = facet_a[].normal
            newfacet[].center = facet_a[].center
        newfacet[].offset = facet_a[].offset
        newfacet[].maxoutside = facet_a[].maxoutside
        newfacet = newfacet[].next
    _ = matchnewfacets(qh)
    zinc_(qh, Ztricoplanar)
    zadd_(qh, Ztricoplanartot, numnew)
    zmax_(qh, Ztricoplanarmax, numnew)
    if not first_vertex:
        first_vertex = qh[].newvertex_list
    qh[].newvertex_list = None
    qh[].visible_list = None
    update_vertexneighbors(qh)
    resetlists(qh, False, False)

def triangulate_link(qh: Ref[QhT], oldfacet_a: Ref[Facet], facet_a: Ref[Facet], oldfacet_b: Ref[Facet], facet_b: Ref[Facet]) raises QhullFailure:
    """qh_triangulate_link: relink facet_a to facet_b via null oldfacet_a or mirrored oldfacet_a and oldfacet_b."""
    var errmirror = False
    if oldfacet_a == oldfacet_b:
        if tracing(qh, 3):
            fprintf(qh, 3052, ferr(qh).address, cformat("qh_triangulate_link: relink neighbors f%d and f%d of null facet f%d\n"), Int32(facet_id(facet_a)), Int32(facet_id(facet_b)), Int32(facet_id(oldfacet_a)))
    else:
        if tracing(qh, 3):
            fprintf(qh, 3021, ferr(qh).address, cformat("qh_triangulate_link: relink neighbors f%d and f%d of mirrored facets f%d and f%d\n"), Int32(facet_id(facet_a)), Int32(facet_id(facet_b)), Int32(facet_id(oldfacet_a)), Int32(facet_id(oldfacet_b)))
    if set_in(facet_a[].neighbors, facet_b):
        if not set_in(facet_b[].neighbors, facet_a):
            errmirror = True
        elif (not facet_a[].has(Facet.REDUNDANT) or not facet_b[].has(Facet.REDUNDANT)
                or not hasmerge(qh[].degen_mergeset, MRGmirror, facet_a, facet_b)):
            appendmergeset(qh, facet_a, facet_b, MRGmirror, 0.0, 1.0)
    elif set_in(facet_b[].neighbors, facet_a):
        errmirror = True
    if errmirror:
        fprintf(qh, 6163, ferr(qh).address, cformat("qhull internal error (qh_triangulate_link): neighbors f%d and f%d do not match for null facet or mirrored facets f%d and f%d\n"), Int32(facet_id(facet_a)), Int32(facet_id(facet_b)), Int32(facet_id(oldfacet_a)), Int32(facet_id(oldfacet_b)))
        errexit2(qh, qh_ERRqhull, facet_a, facet_b)
    set_replace(qh, facet_b[].neighbors, oldfacet_b, facet_a)
    set_replace(qh, facet_a[].neighbors, oldfacet_a, facet_b)

def triangulate_mirror(qh: Ref[QhT], facet_a: Ref[Facet], facet_b: Ref[Facet]) raises QhullFailure:
    """qh_triangulate_mirror: delete two mirrored facets and link their neighbors."""
    if tracing(qh, 3):
        fprintf(qh, 3022, ferr(qh).address, cformat("qh_triangulate_mirror: delete mirrored facets f%d and f%d and link their neighbors\n"), Int32(facet_id(facet_a)), Int32(facet_id(facet_b)))
    var neighbor_n = set_size(qh, facet_a[].neighbors)
    for k in range(Int(neighbor_n)):
        var neighbor_i = Int32(k)
        var neighbor = facet_a[].neighbors[Int(neighbor_i)]
        var neighbor_b = facet_b[].neighbors[Int(neighbor_i)]
        if neighbor == facet_b and neighbor_b == facet_a:
            continue
        elif neighbor[].has(Facet.REDUNDANT) and neighbor_b[].has(Facet.REDUNDANT):
            if hasmerge(qh[].degen_mergeset, MRGmirror, neighbor, neighbor_b):
                continue
        if neighbor[].has(Facet.VISIBLE) and neighbor_b[].has(Facet.VISIBLE):
            continue
        triangulate_link(qh, facet_a, neighbor, facet_b, neighbor_b)
    willdelete(qh, facet_a, None)
    willdelete(qh, facet_b, None)

def triangulate_null(qh: Ref[QhT], facet_a: Ref[Facet]) raises QhullFailure:
    """qh_triangulate_null: remove a null facet (apex == second vertex), linking its two opposing neighbors."""
    if tracing(qh, 3):
        fprintf(qh, 3023, ferr(qh).address, cformat("qh_triangulate_null: delete null facet f%d\n"), Int32(facet_id(facet_a)))
    var neighbor = facet_a[].neighbors[0]
    var otherfacet = facet_a[].neighbors[1]
    triangulate_link(qh, facet_a, neighbor, facet_a, otherfacet)
    willdelete(qh, facet_a, None)

def vertexintersect(qh: Ref[QhT], mut vertexset_a: Set[Vertex], vertexset_b: Set[Vertex]) raises QhullFailure:
    """qh_vertexintersect: intersect *vertexset_a (a temporary set) with vertexset_b."""
    var intersection = vertexintersect_new(qh, vertexset_a, vertexset_b)
    set_tempfree(qh, vertexset_a)
    vertexset_a = intersection
    set_temppush(qh, intersection)

def vertexintersect_new(qh: Ref[QhT], vertexset_a: Set[Vertex], vertexset_b: Set[Vertex]) raises QhullFailure -> Set[Vertex]:
    """qh_vertexintersect_new: a new set of the vertices of both sorted sets."""
    var intersection = set_new[Vertex](qh, qh[].hull_dim - 1)
    var vertex_a = vertexset_a.slots()
    var vertex_b = vertexset_b.slots()
    while vertex_a[] and vertex_b[]:
        if vertex_a[] == vertex_b[]:
            set_append(qh, intersection, vertex_a[])
            vertex_a += 1
            vertex_b += 1
        else:
            if vertex_a[][].id > vertex_b[][].id:
                vertex_a += 1
            else:
                vertex_b += 1
    return intersection

def vertexsubset(vertexset_a: Set[Vertex], vertexset_b: Set[Vertex]) -> Bool:
    """qh_vertexsubset: True if the sorted vertexset_a is a subset of the sorted vertexset_b."""
    var vertex_a = vertexset_a.slots()
    var vertex_b = vertexset_b.slots()
    while True:
        if not vertex_a[]:
            return True
        if not vertex_b[]:
            return False
        if vertex_a[][].id > vertex_b[][].id:
            return False
        if vertex_a[] == vertex_b[]:
            vertex_a += 1
        vertex_b += 1


# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull's statistics (stat_r.c, qh_KEEPstatistics 1).

The statistics live in qhT.qhstat (qhstatT): stats[ZEND] (an 8-byte union of int i and realT r), and
per statistic its doc string, count statistic (short), type (char) and printed flag; id[] lists the
statistics in print order. The qh_allstatA ... qh_allstatI tables below are generated from stat_r.c
(one zdef per zdef_ line, in the same order)."""
from qhull_errors import QhullFailure
from cstdio import cptr, cformat, stderr_file, VERSION
from std.collections import Array
from std.math import sqrt
from raw import load, store
from qhull import cstr, errexit, f64, fprintf, fprintf_stderr, i32, ptr, qh_exit, set_f64, set_i32, \
    set_u32, u32, flag, set_flag, bits, out_ptr, out_addr, IntOut, RealOut, MaybeInt
from qhull_layout import *
from qhull_set import elem_addr, set_size
from qhull_geom import distplane_value, getangle
from qhull_mem import mem_statistics
from qhull_poly2 import checklists

comptime STAT = QH_qhstat
comptime STATS = STAT + QHSTAT_stats
comptime INT_MAX: Int32 = 2147483647
comptime INT_MIN: Int32 = -2147483648


# --- the stat_r.h macros ---

@inline(.always)
def zval_(qh: UInt64, id: Int) -> Int32:
    return i32(qh, STATS + 8 * id)


@inline(.always)
def set_zval(qh: UInt64, id: Int, value: Int32):
    set_i32(qh, STATS + 8 * id, value)


@inline(.always)
def wval_(qh: UInt64, id: Int) -> Float64:
    return f64(qh, STATS + 8 * id)


@inline(.always)
def set_wval(qh: UInt64, id: Int, value: Float64):
    set_f64(qh, STATS + 8 * id, value)


@inline(.always)
def zinc_(qh: UInt64, id: Int):
    set_zval(qh, id, zval_(qh, id) + 1)


@inline(.always)
def zadd_(qh: UInt64, id: Int, value: Int32):
    set_zval(qh, id, zval_(qh, id) + value)


@inline(.always)
def zmax_(qh: UInt64, id: Int, value: Int32):
    """maximize_(stats[id].i, value)."""
    if zval_(qh, id) < value:
        set_zval(qh, id, value)


@inline(.always)
def wadd_(qh: UInt64, id: Int, value: Float64):
    set_wval(qh, id, wval_(qh, id) + value)


@inline(.always)
def wmax_(qh: UInt64, id: Int, value: Float64):
    if wval_(qh, id) < value:
        set_wval(qh, id, value)


@inline(.always)
def wmin_(qh: UInt64, id: Int, value: Float64):
    if wval_(qh, id) > value:
        set_wval(qh, id, value)


@inline(.always)
def stat_type(qh: UInt64, id: Int) -> Int32:
    return Int32(load[Int8](qh + UInt64(STAT + QHSTAT_type + id)))


@inline(.always)
def stat_count(qh: UInt64, id: Int) -> Int32:
    return Int32(load[Int16](qh + UInt64(STAT + QHSTAT_count + 2 * id)))


@inline(.always)
def stat_doc(qh: UInt64, id: Int) -> UInt64:
    return ptr(qh, STAT + QHSTAT_doc + 8 * id)


@inline(.always)
def stat_id(qh: UInt64, i: Int) -> Int:
    return Int(load[UInt8](qh + UInt64(STAT + QHSTAT_id + i)))


@inline(.always)
def stat_printed(qh: UInt64, id: Int) -> Bool:
    return load[UInt8](qh + UInt64(STAT + QHSTAT_printed + id)) != 0


@inline(.always)
def init_i(qh: UInt64, stype: Int32) -> Int32:
    return i32(qh, STAT + QHSTAT_init + 8 * Int(UInt8(stype)))


@inline(.always)
def init_r(qh: UInt64, stype: Int32) -> Float64:
    return f64(qh, STAT + QHSTAT_init + 8 * Int(UInt8(stype)))


@inline(.always)
def count_i(qh: UInt64, id: Int) -> Int32:
    return zval_(qh, Int(UInt8(stat_count(qh, id) & 0xFF)))


def zdef(qh: UInt64, stype: Int32, name: Int, doc: UInt64, cnt: Int):
    """zdef_ / zzdef_: appends statistic name to the print order with its doc, type and count."""
    var next = Int(i32(qh, STAT + QHSTAT_next))
    store[UInt8](qh + UInt64(STAT + QHSTAT_id + next), UInt8(name))
    set_i32(qh, STAT + QHSTAT_next, Int32(next + 1))
    store[UInt64](qh + UInt64(STAT + QHSTAT_doc + 8 * name), doc)
    store[Int16](qh + UInt64(STAT + QHSTAT_count + 2 * name), Int16(cnt))
    store[Int8](qh + UInt64(STAT + QHSTAT_type + name), Int8(stype))


def allstat_a(qh: UInt64):
    zdef(qh, zdoc, Zdoc2, cstr("precision statistics"), -1)
    zdef(qh, zinc, Znewvertex, UInt64(0), -1)
    zdef(qh, wadd, Wnewvertex, cstr("ave. distance of a new vertex to a facet"), Znewvertex)
    zdef(qh, wmax, Wnewvertexmax, cstr("max. distance of a new vertex to a facet"), -1)
    zdef(qh, wmax, Wvertexmax, cstr("max. distance of an output vertex to a facet"), -1)
    zdef(qh, wmin, Wvertexmin, cstr("min. distance of an output vertex to a facet"), -1)
    zdef(qh, wmin, Wmindenom, cstr("min. denominator in hyperplane computation"), -1)
    set_i32(qh, QH_qhstat + QHSTAT_precision, i32(qh, QH_qhstat + QHSTAT_next))
    zdef(qh, zdoc, Zdoc3, cstr("precision problems (corrected unless 'Q0' or an error)"), -1)
    zdef(qh, zinc, Zcoplanarridges, cstr("coplanar half ridges in output"), -1)
    zdef(qh, zinc, Zconcaveridges, cstr("concave half ridges in output"), -1)
    zdef(qh, zinc, Zflippedfacets, cstr("flipped facets"), -1)
    zdef(qh, zinc, Zcoplanarhorizon, cstr("coplanar horizon facets for new vertices"), -1)
    zdef(qh, zinc, Zcoplanarpart, cstr("coplanar points during partitioning"), -1)
    zdef(qh, zinc, Zminnorm, cstr("degenerate hyperplanes recomputed with gaussian elimination"), -1)
    zdef(qh, zinc, Znearlysingular, cstr("nearly singular or axis-parallel hyperplanes"), -1)
    zdef(qh, zinc, Zback0, cstr("zero divisors during back substitute"), -1)
    zdef(qh, zinc, Zgauss0, cstr("zero divisors during gaussian elimination"), -1)
    zdef(qh, zinc, Zmultiridge, cstr("dupridges with multiple neighbors"), -1)
    zdef(qh, zinc, Zflipridge, cstr("dupridges with flip facet into good neighbor"), -1)
    zdef(qh, zinc, Zflipridge2, cstr("dupridges with flip facet into good flip neighbor"), -1)


def allstat_b(qh: UInt64):
    zdef(qh, zdoc, Zdoc1, cstr("summary information"), -1)
    zdef(qh, zinc, Zvertices, cstr("number of vertices in output"), -1)
    zdef(qh, zinc, Znumfacets, cstr("number of facets in output"), -1)
    zdef(qh, zinc, Znonsimplicial, cstr("number of non-simplicial facets in output"), -1)
    zdef(qh, zinc, Znowsimplicial, cstr("simplicial facets that were non-simplicial"), -1)
    zdef(qh, zinc, Znumridges, cstr("number of ridges in output"), -1)
    zdef(qh, zadd, Znumridges, cstr("average number of ridges per facet"), Znumfacets)
    zdef(qh, zmax, Zmaxridges, cstr("maximum number of ridges"), -1)
    zdef(qh, zadd, Znumneighbors, cstr("average number of neighbors per facet"), Znumfacets)
    zdef(qh, zmax, Zmaxneighbors, cstr("maximum number of neighbors"), -1)
    zdef(qh, zadd, Znumvertices, cstr("average number of vertices per facet"), Znumfacets)
    zdef(qh, zmax, Zmaxvertices, cstr("maximum number of vertices"), -1)
    zdef(qh, zadd, Znumvneighbors, cstr("average number of neighbors per vertex"), Zvertices)
    zdef(qh, zmax, Zmaxvneighbors, cstr("maximum number of neighbors"), -1)
    zdef(qh, wadd, Wcpu, cstr("cpu seconds for qhull after input"), -1)
    zdef(qh, zinc, Ztotvertices, cstr("vertices created altogether"), -1)
    zdef(qh, zinc, Zsetplane, cstr("facets created altogether"), -1)
    zdef(qh, zinc, Ztotridges, cstr("ridges created altogether"), -1)
    zdef(qh, zinc, Zpostfacets, cstr("facets before post merge"), -1)
    zdef(qh, zadd, Znummergetot, cstr("average merges per facet (at most 511)"), Znumfacets)
    zdef(qh, zmax, Znummergemax, cstr("  maximum merges for a facet (at most 511)"), -1)
    zdef(qh, zinc, Zangle, UInt64(0), -1)
    zdef(qh, wadd, Wangle, cstr("average cosine (angle) of facet normals for all ridges"), Zangle)
    zdef(qh, wmax, Wanglemax, cstr("  maximum cosine of facet normals (flatest) across a ridge"), -1)
    zdef(qh, wmin, Wanglemin, cstr("  minimum cosine of facet normals (sharpest) across a ridge"), -1)
    zdef(qh, wadd, Wareatot, cstr("total area of facets"), -1)
    zdef(qh, wmax, Wareamax, cstr("  maximum facet area"), -1)
    zdef(qh, wmin, Wareamin, cstr("  minimum facet area"), -1)


def allstat_c(qh: UInt64):
    zdef(qh, zdoc, Zdoc9, cstr("build hull statistics"), -1)
    zdef(qh, zinc, Zprocessed, cstr("points processed"), -1)
    zdef(qh, zinc, Zretry, cstr("retries due to precision problems"), -1)
    zdef(qh, wmax, Wretrymax, cstr("  max. random joggle"), -1)
    zdef(qh, zmax, Zmaxvertex, cstr("max. vertices at any one time"), -1)
    zdef(qh, zinc, Ztotvisible, cstr("ave. visible facets per iteration"), Zprocessed)
    zdef(qh, zinc, Zinsidevisible, cstr("  ave. visible facets without an horizon neighbor"), Zprocessed)
    zdef(qh, zadd, Zvisfacettot, cstr("  ave. facets deleted per iteration"), Zprocessed)
    zdef(qh, zmax, Zvisfacetmax, cstr("    maximum"), -1)
    zdef(qh, zadd, Zvisvertextot, cstr("ave. visible vertices per iteration"), Zprocessed)
    zdef(qh, zmax, Zvisvertexmax, cstr("    maximum"), -1)
    zdef(qh, zinc, Ztothorizon, cstr("ave. horizon facets per iteration"), Zprocessed)
    zdef(qh, zadd, Znewfacettot, cstr("ave. new or merged facets per iteration"), Zprocessed)
    zdef(qh, zmax, Znewfacetmax, cstr("    maximum (includes initial simplex)"), -1)
    zdef(qh, wadd, Wnewbalance, cstr("average new facet balance"), Zprocessed)
    zdef(qh, wadd, Wnewbalance2, cstr("  standard deviation"), -1)
    zdef(qh, wadd, Wpbalance, cstr("average partition balance"), Zpbalance)
    zdef(qh, wadd, Wpbalance2, cstr("  standard deviation"), -1)
    zdef(qh, zinc, Zpbalance, cstr("  count"), -1)
    zdef(qh, zinc, Zsearchpoints, cstr("searches of all points for initial simplex"), -1)
    zdef(qh, zinc, Zdetfacetarea, cstr("determinants for facet area"), -1)
    zdef(qh, zinc, Znoarea, cstr("  determinants not computed because vertex too low"), -1)
    zdef(qh, zinc, Zdetsimplex, cstr("determinants for initial hull or voronoi vertices"), -1)
    zdef(qh, zinc, Znotmax, cstr("points ignored (!above max_outside)"), -1)
    zdef(qh, zinc, Zpinchedapex, cstr("points ignored (pinched apex)"), -1)
    zdef(qh, zinc, Znotgood, cstr("points ignored (!above a good facet)"), -1)
    zdef(qh, zinc, Znotgoodnew, cstr("points ignored (didn't create a good new facet)"), -1)
    zdef(qh, zinc, Zgoodfacet, cstr("good facets found"), -1)
    zdef(qh, zinc, Znumvisibility, cstr("distance tests for facet visibility"), -1)
    zdef(qh, zinc, Zdistvertex, cstr("distance tests to report minimum vertex"), -1)
    zdef(qh, zinc, Ztotcheck, cstr("points checked for facets' outer planes"), -1)
    zdef(qh, zinc, Zcheckpart, cstr("  ave. distance tests per check"), Ztotcheck)


def allstat_d(qh: UInt64):
    zdef(qh, zinc, Zvisit, cstr("resets of visit_id"), -1)
    zdef(qh, zinc, Zvvisit, cstr("  resets of vertex_visit"), -1)
    zdef(qh, zmax, Zvisit2max, cstr("  max visit_id/2"), -1)
    zdef(qh, zmax, Zvvisit2max, cstr("  max vertex_visit/2"), -1)
    zdef(qh, zdoc, Zdoc4, cstr("partitioning statistics (see previous for outer planes)"), -1)
    zdef(qh, zadd, Zdelvertextot, cstr("total vertices deleted"), -1)
    zdef(qh, zmax, Zdelvertexmax, cstr("    maximum vertices deleted per iteration"), -1)
    zdef(qh, zinc, Zfindbest, cstr("calls to findbest"), -1)
    zdef(qh, zadd, Zfindbesttot, cstr(" ave. facets tested"), Zfindbest)
    zdef(qh, zmax, Zfindbestmax, cstr(" max. facets tested"), -1)
    zdef(qh, zadd, Zfindcoplanar, cstr(" ave. coplanar search"), Zfindbest)
    zdef(qh, zinc, Zfindnew, cstr("calls to findbestnew"), -1)
    zdef(qh, zadd, Zfindnewtot, cstr(" ave. facets tested"), Zfindnew)
    zdef(qh, zmax, Zfindnewmax, cstr(" max. facets tested"), -1)
    zdef(qh, zinc, Zfindnewjump, cstr(" ave. clearly better"), Zfindnew)
    zdef(qh, zinc, Zfindnewsharp, cstr(" calls due to qh_sharpnewfacets"), -1)
    zdef(qh, zinc, Zfindhorizon, cstr("calls to findhorizon"), -1)
    zdef(qh, zadd, Zfindhorizontot, cstr(" ave. facets tested"), Zfindhorizon)
    zdef(qh, zmax, Zfindhorizonmax, cstr(" max. facets tested"), -1)
    zdef(qh, zinc, Zfindjump, cstr(" ave. clearly better"), Zfindhorizon)
    zdef(qh, zinc, Znewbesthorizon, cstr(" new bestfacets during qh_findbesthorizon"), -1)
    zdef(qh, zinc, Zpartangle, cstr("angle tests for repartitioned coplanar points"), -1)
    zdef(qh, zinc, Zpartcorner, cstr("  repartitioned coplanar points above a corner facet"), -1)
    zdef(qh, zinc, Zparthidden, cstr("  repartitioned coplanar points above a hidden facet"), -1)
    zdef(qh, zinc, Zparttwisted, cstr("  repartitioned coplanar points above a twisted facet"), -1)


def allstat_e(qh: UInt64):
    zdef(qh, zinc, Zpartinside, cstr("inside points"), -1)
    zdef(qh, zinc, Zpartnear, cstr("  near inside points kept with a facet"), -1)
    zdef(qh, zinc, Zcoplanarinside, cstr("  inside points that were coplanar with a facet"), -1)
    zdef(qh, zinc, Zbestlower, cstr("calls to findbestlower"), -1)
    zdef(qh, zinc, Zbestlowerv, cstr("  with search of vertex neighbors"), -1)
    zdef(qh, zinc, Zbestlowerall, cstr("  with rare search of all facets"), -1)
    zdef(qh, zmax, Zbestloweralln, cstr("  facets per search of all facets"), -1)
    zdef(qh, wadd, Wmaxout, cstr("difference in max_outside at final check"), -1)
    zdef(qh, zinc, Zpartitionall, cstr("distance tests for initial partition"), -1)
    zdef(qh, zinc, Ztotpartition, cstr("partitions of a point"), -1)
    zdef(qh, zinc, Zpartition, cstr("distance tests for partitioning"), -1)
    zdef(qh, zinc, Zdistcheck, cstr("distance tests for checking flipped facets"), -1)
    zdef(qh, zinc, Zdistconvex, cstr("distance tests for checking convexity"), -1)
    zdef(qh, zinc, Zdistgood, cstr("distance tests for checking good point"), -1)
    zdef(qh, zinc, Zdistio, cstr("distance tests for output"), -1)
    zdef(qh, zinc, Zdiststat, cstr("distance tests for statistics"), -1)
    zdef(qh, zinc, Zdistplane, cstr("total number of distance tests"), -1)
    zdef(qh, zinc, Ztotpartcoplanar, cstr("partitions of coplanar points or deleted vertices"), -1)
    zdef(qh, zinc, Zpartcoplanar, cstr("   distance tests for these partitions"), -1)
    zdef(qh, zinc, Zcomputefurthest, cstr("distance tests for computing furthest"), -1)


def allstat_e2(qh: UInt64):
    zdef(qh, zdoc, Zdoc5, cstr("statistics for matching ridges"), -1)
    zdef(qh, zinc, Zhashlookup, cstr("total lookups for matching ridges of new facets"), -1)
    zdef(qh, zinc, Zhashtests, cstr("average number of tests to match a ridge"), Zhashlookup)
    zdef(qh, zinc, Zhashridge, cstr("total lookups of subridges (duplicates and boundary)"), -1)
    zdef(qh, zinc, Zhashridgetest, cstr("average number of tests per subridge"), Zhashridge)
    zdef(qh, zinc, Zdupsame, cstr("duplicated ridges in same merge cycle"), -1)
    zdef(qh, zinc, Zdupflip, cstr("duplicated ridges with flipped facets"), -1)
    zdef(qh, zdoc, Zdoc6, cstr("statistics for determining merges"), -1)
    zdef(qh, zinc, Zangletests, cstr("angles computed for ridge convexity"), -1)
    zdef(qh, zinc, Zbestcentrum, cstr("best merges used centrum instead of vertices"), -1)
    zdef(qh, zinc, Zbestdist, cstr("distance tests for best merge"), -1)
    zdef(qh, zinc, Zcentrumtests, cstr("distance tests for centrum convexity"), -1)
    zdef(qh, zinc, Zvertextests, cstr("distance tests for vertex convexity"), -1)
    zdef(qh, zinc, Zdistzero, cstr("distance tests for checking simplicial convexity"), -1)
    zdef(qh, zinc, Zcoplanarangle, cstr("coplanar angles in getmergeset"), -1)
    zdef(qh, zinc, Zcoplanarcentrum, cstr("coplanar centrums or vertices in getmergeset"), -1)
    zdef(qh, zinc, Zconcaveridge, cstr("concave ridges in getmergeset"), -1)
    zdef(qh, zinc, Zconcavecoplanarridge, cstr("concave-coplanar ridges in getmergeset"), -1)
    zdef(qh, zinc, Ztwistedridge, cstr("twisted ridges in getmergeset"), -1)


def allstat_f(qh: UInt64):
    zdef(qh, zdoc, Zdoc7, cstr("statistics for merging"), -1)
    zdef(qh, zinc, Zpremergetot, cstr("merge iterations"), -1)
    zdef(qh, zadd, Zmergeinittot, cstr("ave. initial non-convex ridges per iteration"), Zpremergetot)
    zdef(qh, zadd, Zmergeinitmax, cstr("  maximum"), -1)
    zdef(qh, zadd, Zmergesettot, cstr("  ave. additional non-convex ridges per iteration"), Zpremergetot)
    zdef(qh, zadd, Zmergesetmax, cstr("  maximum additional in one pass"), -1)
    zdef(qh, zadd, Zmergeinittot2, cstr("initial non-convex ridges for post merging"), -1)
    zdef(qh, zadd, Zmergesettot2, cstr("  additional non-convex ridges"), -1)
    zdef(qh, wmax, Wmaxoutside, cstr("max distance of vertex or coplanar point above facet (w/roundoff)"), -1)
    zdef(qh, wmin, Wminvertex, cstr("max distance of vertex below facet (or roundoff)"), -1)
    zdef(qh, zinc, Zwidefacet, cstr("centrums frozen due to a wide merge"), -1)
    zdef(qh, zinc, Zwidevertices, cstr("centrums frozen due to extra vertices"), -1)
    zdef(qh, zinc, Ztotmerge, cstr("total number of facets or cycles of facets merged"), -1)
    zdef(qh, zinc, Zmergesimplex, cstr("merged a simplex"), -1)
    zdef(qh, zinc, Zonehorizon, cstr("simplices merged into coplanar horizon"), -1)
    zdef(qh, zinc, Zcyclehorizon, cstr("cycles of facets merged into coplanar horizon"), -1)
    zdef(qh, zadd, Zcyclefacettot, cstr("  ave. facets per cycle"), Zcyclehorizon)
    zdef(qh, zmax, Zcyclefacetmax, cstr("  max. facets"), -1)
    zdef(qh, zinc, Zmergeintocoplanar, cstr("new facets merged into coplanar horizon"), -1)
    zdef(qh, zinc, Zmergeintohorizon, cstr("new facets merged into horizon"), -1)
    zdef(qh, zinc, Zmergenew, cstr("new facets merged"), -1)
    zdef(qh, zinc, Zmergehorizon, cstr("horizon facets merged into new facets"), -1)
    zdef(qh, zinc, Zmergevertex, cstr("vertices deleted by merging"), -1)
    zdef(qh, zinc, Zcyclevertex, cstr("vertices deleted by merging into coplanar horizon"), -1)
    zdef(qh, zinc, Zdegenvertex, cstr("vertices deleted by degenerate facet"), -1)
    zdef(qh, zinc, Zmergeflipdup, cstr("merges due to flipped facets in duplicated ridge"), -1)
    zdef(qh, zinc, Zredundant, cstr("merges due to redundant neighbors"), -1)
    zdef(qh, zinc, Zredundantmerge, cstr("  detected by qh_test_nonsimplicial_merge instead of qh_test_redundant_neighbors"), -1)
    zdef(qh, zadd, Ztestvneighbor, cstr("non-convex vertex neighbors"), -1)


def allstat_g(qh: UInt64):
    zdef(qh, zinc, Zacoplanar, cstr("merges due to angle coplanar facets"), -1)
    zdef(qh, wadd, Wacoplanartot, cstr("  average merge distance"), Zacoplanar)
    zdef(qh, wmax, Wacoplanarmax, cstr("  maximum merge distance"), -1)
    zdef(qh, zinc, Zcoplanar, cstr("merges due to coplanar facets"), -1)
    zdef(qh, wadd, Wcoplanartot, cstr("  average merge distance"), Zcoplanar)
    zdef(qh, wmax, Wcoplanarmax, cstr("  maximum merge distance"), -1)
    zdef(qh, zinc, Zconcave, cstr("merges due to concave facets"), -1)
    zdef(qh, wadd, Wconcavetot, cstr("  average merge distance"), Zconcave)
    zdef(qh, wmax, Wconcavemax, cstr("  maximum merge distance"), -1)
    zdef(qh, zinc, Zconcavecoplanar, cstr("merges due to concave-coplanar facets"), -1)
    zdef(qh, wadd, Wconcavecoplanartot, cstr("  average merge distance"), Zconcavecoplanar)
    zdef(qh, wmax, Wconcavecoplanarmax, cstr("  maximum merge distance"), -1)
    zdef(qh, zinc, Zavoidold, cstr("coplanar/concave merges due to avoiding old merge"), -1)
    zdef(qh, wadd, Wavoidoldtot, cstr("  average merge distance"), Zavoidold)
    zdef(qh, wmax, Wavoidoldmax, cstr("  maximum merge distance"), -1)
    zdef(qh, zinc, Zdegen, cstr("merges due to degenerate facets"), -1)
    zdef(qh, wadd, Wdegentot, cstr("  average merge distance"), Zdegen)
    zdef(qh, wmax, Wdegenmax, cstr("  maximum merge distance"), -1)
    zdef(qh, zinc, Zflipped, cstr("merges due to removing flipped facets"), -1)
    zdef(qh, wadd, Wflippedtot, cstr("  average merge distance"), Zflipped)
    zdef(qh, wmax, Wflippedmax, cstr("  maximum merge distance"), -1)
    zdef(qh, zinc, Zduplicate, cstr("merges due to dupridges"), -1)
    zdef(qh, wadd, Wduplicatetot, cstr("  average merge distance"), Zduplicate)
    zdef(qh, wmax, Wduplicatemax, cstr("  maximum merge distance"), -1)
    zdef(qh, zinc, Ztwisted, cstr("merges due to twisted facets"), -1)
    zdef(qh, wadd, Wtwistedtot, cstr("  average merge distance"), Ztwisted)
    zdef(qh, wmax, Wtwistedmax, cstr("  maximum merge distance"), -1)


def allstat_h(qh: UInt64):
    zdef(qh, zdoc, Zdoc8, cstr("statistics for vertex merges"), -1)
    zdef(qh, zinc, Zpinchduplicate, cstr("merge pinched vertices for a duplicate ridge"), -1)
    zdef(qh, zinc, Zpinchedvertex, cstr("merge pinched vertices for a dupridge"), -1)
    zdef(qh, zinc, Zrenameshare, cstr("renamed vertices shared by two facets"), -1)
    zdef(qh, zinc, Zrenamepinch, cstr("renamed vertices in a pinched facet"), -1)
    zdef(qh, zinc, Zrenameall, cstr("renamed vertices shared by multiple facets"), -1)
    zdef(qh, zinc, Zfindfail, cstr("rename failures due to duplicated ridges"), -1)
    zdef(qh, zinc, Znewvertexridge, cstr("  found new vertex in ridge"), -1)
    zdef(qh, zinc, Zdelridge, cstr("deleted ridges due to renamed vertices"), -1)
    zdef(qh, zinc, Zdropneighbor, cstr("dropped neighbors due to renamed vertices"), -1)
    zdef(qh, zinc, Zdropdegen, cstr("merge degenerate facets due to dropped neighbors"), -1)
    zdef(qh, zinc, Zdelfacetdup, cstr("  facets deleted because of no neighbors"), -1)
    zdef(qh, zinc, Zremvertex, cstr("vertices removed from facets due to no ridges"), -1)
    zdef(qh, zinc, Zremvertexdel, cstr("  deleted"), -1)
    zdef(qh, zinc, Zretryadd, cstr("retry qh_addpoint after merge pinched vertex"), -1)
    zdef(qh, zadd, Zretryaddtot, cstr("  tot. merge pinched vertex due to dupridge"), -1)
    zdef(qh, zmax, Zretryaddmax, cstr("  max. merge pinched vertex for a qh_addpoint"), -1)
    zdef(qh, zinc, Zintersectnum, cstr("vertex intersections for locating redundant vertices"), -1)
    zdef(qh, zinc, Zintersectfail, cstr("intersections failed to find a redundant vertex"), -1)
    zdef(qh, zinc, Zintersect, cstr("intersections found redundant vertices"), -1)
    zdef(qh, zadd, Zintersecttot, cstr("   ave. number found per vertex"), Zintersect)
    zdef(qh, zmax, Zintersectmax, cstr("   max. found for a vertex"), -1)
    zdef(qh, zinc, Zvertexridge, UInt64(0), -1)
    zdef(qh, zadd, Zvertexridgetot, cstr("  ave. number of ridges per tested vertex"), Zvertexridge)
    zdef(qh, zmax, Zvertexridgemax, cstr("  max. number of ridges per tested vertex"), -1)
    zdef(qh, zdoc, Zdoc10, cstr("memory usage statistics (in bytes)"), -1)
    zdef(qh, zadd, Zmemfacets, cstr("for facets and their normals, neighbor and vertex sets"), -1)
    zdef(qh, zadd, Zmemvertices, cstr("for vertices and their neighbor sets"), -1)
    zdef(qh, zadd, Zmempoints, cstr("for input points, outside and coplanar sets, and qhT"), -1)
    zdef(qh, zadd, Zmemridges, cstr("for ridges and their vertex sets"), -1)


def allstat_i(qh: UInt64):
    set_i32(qh, QH_qhstat + QHSTAT_vridges, i32(qh, QH_qhstat + QHSTAT_next))
    zdef(qh, zdoc, Zdoc11, cstr("Voronoi ridge statistics"), -1)
    zdef(qh, zinc, Zridge, cstr("non-simplicial Voronoi vertices for all ridges"), -1)
    zdef(qh, wadd, Wridge, cstr("  ave. distance to ridge"), Zridge)
    zdef(qh, wmax, Wridgemax, cstr("  max. distance to ridge"), -1)
    zdef(qh, zinc, Zridgemid, cstr("bounded ridges"), -1)
    zdef(qh, wadd, Wridgemid, cstr("  ave. distance of midpoint to ridge"), Zridgemid)
    zdef(qh, wmax, Wridgemidmax, cstr("  max. distance of midpoint to ridge"), -1)
    zdef(qh, zinc, Zridgeok, cstr("bounded ridges with ok normal"), -1)
    zdef(qh, wadd, Wridgeok, cstr("  ave. angle to ridge"), Zridgeok)
    zdef(qh, wmax, Wridgeokmax, cstr("  max. angle to ridge"), -1)
    zdef(qh, zinc, Zridge0, cstr("bounded ridges with near-zero normal"), -1)
    zdef(qh, wadd, Wridge0, cstr("  ave. angle to ridge"), Zridge0)
    zdef(qh, wmax, Wridge0max, cstr("  max. angle to ridge"), -1)
    zdef(qh, zdoc, Zdoc12, cstr("Triangulation statistics ('Qt')"), -1)
    zdef(qh, zinc, Ztricoplanar, cstr("non-simplicial facets triangulated"), -1)
    zdef(qh, zadd, Ztricoplanartot, cstr("  ave. new facets created (may be deleted)"), Ztricoplanar)
    zdef(qh, zmax, Ztricoplanarmax, cstr("  max. new facets created"), -1)
    zdef(qh, zinc, Ztrinull, cstr("null new facets deleted (duplicated vertex)"), -1)
    zdef(qh, zinc, Ztrimirror, cstr("mirrored pairs of new facets deleted (same vertices)"), -1)
    zdef(qh, zinc, Ztridegen, cstr("degenerate new facets in output (same ridge)"), -1)


def allstatistics(qh: UInt64):
    """qh_allstatistics: resets the printed flag of every statistic."""
    var i = ZEND
    while i:
        i -= 1
        store[UInt8](qh + UInt64(STAT + QHSTAT_printed + i), 0)


@inline(.always)
def addr(qh: UInt64, offset: Int) -> UInt64:
    return qh + UInt64(offset)


def collectstatistics(qh: UInt64) raises QhullFailure:
    """qh_collectstatistics: collects the statistics of qh.facet_list."""
    var dist: Float64
    set_u32(qh, QH_old_randomdist, u32(qh, QH_RANDOMdist))
    set_u32(qh, QH_RANDOMdist, 0)
    set_zval(qh, Zmempoints, i32(qh, QH_num_points) * i32(qh, QH_normal_size) + Int32(QH_SIZE))
    set_zval(qh, Zmemfacets, 0)
    set_zval(qh, Zmemridges, 0)
    set_zval(qh, Zmemvertices, 0)
    set_zval(qh, Zangle, 0)
    set_wval(qh, Wangle, 0.0)
    set_zval(qh, Znumridges, 0)
    set_zval(qh, Znumfacets, 0)
    set_zval(qh, Znumneighbors, 0)
    set_zval(qh, Znumvertices, 0)
    set_zval(qh, Znumvneighbors, 0)
    set_zval(qh, Znummergetot, 0)
    set_zval(qh, Znummergemax, 0)
    set_zval(qh, Zvertices, i32(qh, QH_num_vertices) - set_size(qh, ptr(qh, QH_del_vertices)))
    if u32(qh, QH_MERGING) or u32(qh, QH_APPROXhull) or f64(qh, QH_JOGGLEmax) < REALmax / 2:
        wmax_(qh, Wmaxoutside, f64(qh, QH_max_outside))
    if u32(qh, QH_MERGING):
        wmin_(qh, Wminvertex, f64(qh, QH_min_vertex))
    if checklists(qh, ptr(qh, QH_facet_list)) == 0:
        fprintf(qh, 6373, cptr(ptr(qh, QH_ferr)), cformat("qhull internal error: qh_checklists failed on qh_collectstatistics\n"))
        if not u32(qh, QH_ERREXITcalled):
            errexit(qh, qh_ERRqhull)
    # FORALLfacets: facet && facet->next
    var facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        set_flag(facet, FACET_seen_BIT, False)
        facet = ptr(facet, FACET_next)
    if u32(qh, QH_DELAUNAY):
        facet = ptr(qh, QH_facet_list)
        while facet and ptr(facet, FACET_next):
            if UInt32(flag(facet, FACET_upperdelaunay_BIT)) != u32(qh, QH_UPPERdelaunay):
                set_flag(facet, FACET_seen_BIT, True)  # remove from angle statistics
            facet = ptr(facet, FACET_next)
    var hull_dim = i32(qh, QH_hull_dim)
    facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        var current = facet
        facet = ptr(facet, FACET_next)
        if flag(current, FACET_visible_BIT) and u32(qh, QH_NEWfacets):
            continue
        var sizvertices = set_size(qh, ptr(current, FACET_vertices))
        var sizneighbors = set_size(qh, ptr(current, FACET_neighbors))
        var sizridges = set_size(qh, ptr(current, FACET_ridges))
        zinc_(qh, Znumfacets)
        zadd_(qh, Znumvertices, sizvertices)
        zmax_(qh, Zmaxvertices, sizvertices)
        zadd_(qh, Znumneighbors, sizneighbors)
        zmax_(qh, Zmaxneighbors, sizneighbors)
        var nummerge = Int32(bits(current, FACET_nummerge_BIT, FACET_nummerge_WIDTH))
        zadd_(qh, Znummergetot, nummerge)
        zmax_(qh, Znummergemax, nummerge)
        if not flag(current, FACET_simplicial_BIT):
            if sizvertices == hull_dim:
                zinc_(qh, Znowsimplicial)
            else:
                zinc_(qh, Znonsimplicial)
        if sizridges:
            zadd_(qh, Znumridges, sizridges)
            zmax_(qh, Zmaxridges, sizridges)
        zadd_(qh, Zmemfacets, Int32(FACET_SIZE) + i32(qh, QH_normal_size) + 2 * Int32(SET_SIZE)
              + SETelemsize * (sizneighbors + sizvertices))
        if ptr(current, FACET_ridges):
            # sizridges * (...) / 2: both factors are non-negative, so // is C's division
            zadd_(qh, Zmemridges, Int32(SET_SIZE) + SETelemsize * sizridges + sizridges
                  * (Int32(RIDGE_SIZE) + Int32(SET_SIZE) + SETelemsize * (hull_dim - 1)) // 2)
        if ptr(current, FACET_outsideset):
            zadd_(qh, Zmempoints, Int32(SET_SIZE) + SETelemsize * set_size(qh, ptr(current, FACET_outsideset)))
        if ptr(current, FACET_coplanarset):
            zadd_(qh, Zmempoints, Int32(SET_SIZE) + SETelemsize * set_size(qh, ptr(current, FACET_coplanarset)))
        if flag(current, FACET_seen_BIT):  # Delaunay upper envelope
            continue
        set_flag(current, FACET_seen_BIT, True)
        var normal = ptr(current, FACET_normal)
        var neighbors = ptr(current, FACET_neighbors)
        if neighbors:  # FOREACHneighbor_(facet)
            var neighborp = elem_addr(neighbors, 0)
            var neighbor = load[UInt64](neighborp)
            while neighbor:
                neighborp += 8
                if not (neighbor == qh_DUPLICATEridge or neighbor == qh_MERGEridge
                        or flag(neighbor, FACET_seen_BIT) or not normal or not ptr(neighbor, FACET_normal)):
                    var dotproduct = getangle(qh, normal, ptr(neighbor, FACET_normal))
                    zinc_(qh, Zangle)
                    wadd_(qh, Wangle, dotproduct)
                    wmax_(qh, Wanglemax, dotproduct)
                    wmin_(qh, Wanglemin, dotproduct)
                neighbor = load[UInt64](neighborp)
        if normal:
            var vertices = ptr(current, FACET_vertices)
            if vertices:  # FOREACHvertex_(facet->vertices)
                var vertexp = elem_addr(vertices, 0)
                var vertex = load[UInt64](vertexp)
                while vertex:
                    vertexp += 8
                    zinc_(qh, Zdiststat)
                    dist = distplane_value(qh, ptr(vertex, VERTEX_point), current)
                    wmax_(qh, Wvertexmax, dist)
                    wmin_(qh, Wvertexmin, dist)
                    vertex = load[UInt64](vertexp)
    # FORALLvertices: vertex && vertex->next
    var vertex = ptr(qh, QH_vertex_list)
    while vertex and ptr(vertex, VERTEX_next):
        var current = vertex
        vertex = ptr(vertex, VERTEX_next)
        if flag(current, VERTEX_deleted_BIT):
            continue
        zadd_(qh, Zmemvertices, Int32(VERTEX_SIZE))
        var neighbors = ptr(current, VERTEX_neighbors)
        if neighbors:
            var sizneighbors = set_size(qh, neighbors)
            zadd_(qh, Znumvneighbors, sizneighbors)
            zmax_(qh, Zmaxvneighbors, sizneighbors)
            zadd_(qh, Zmemvertices, Int32(VERTEX_SIZE) + SETelemsize * sizneighbors)
    set_u32(qh, QH_RANDOMdist, u32(qh, QH_old_randomdist))


def initstatistics(qh: UInt64):
    """qh_initstatistics: defines the statistics and sets them to the initial value of their type. Only
    qhmem.ferr is defined on the first call: no qh_errexit, qh_fprintf or qh.ferr."""
    allstatistics(qh)
    set_i32(qh, STAT + QHSTAT_next, 0)
    allstat_a(qh)
    allstat_b(qh)
    allstat_c(qh)
    allstat_d(qh)
    allstat_e(qh)
    allstat_e2(qh)
    allstat_f(qh)
    allstat_g(qh)
    allstat_h(qh)
    allstat_i(qh)
    comptime ID_LENGTH = ZEND + 10  # sizeof(qh->qhstat.id): unsigned char id[ZEND+10]
    if Int(i32(qh, STAT + QHSTAT_next)) > ID_LENGTH:
        fprintf_stderr(6184, cptr(stderr_file()), cformat("qhull internal error (qh_initstatistics): increase size of qhstat.id[].  qhstat.next %d should be <= sizeof(qh->qhstat.id) %d\n"), Int32(i32(qh, STAT + QHSTAT_next)), Int32(ID_LENGTH))
        qh_exit(qh_ERRqhull)  # can not use qh_errexit()
    set_i32(qh, STAT + QHSTAT_init + 8 * Int(zinc), 0)
    set_i32(qh, STAT + QHSTAT_init + 8 * Int(zadd), 0)
    set_i32(qh, STAT + QHSTAT_init + 8 * Int(zmin), INT_MAX)
    set_i32(qh, STAT + QHSTAT_init + 8 * Int(zmax), INT_MIN)
    set_f64(qh, STAT + QHSTAT_init + 8 * Int(wadd), 0)
    set_f64(qh, STAT + QHSTAT_init + 8 * Int(wmin), REALmax)
    set_f64(qh, STAT + QHSTAT_init + 8 * Int(wmax), -REALmax)
    for i in range(ZEND):
        var stype = stat_type(qh, i)
        if stype > ZTYPEreal:
            set_wval(qh, i, init_r(qh, stype))
        elif stype != zdoc:
            set_zval(qh, i, init_i(qh, stype))


def nostatistic(qh: UInt64, i: Int) -> Bool:
    """qh_nostatistic: True if statistic i still has its initial value."""
    var stype = stat_type(qh, i)
    if (stype > ZTYPEreal and wval_(qh, i) == init_r(qh, stype)) or (
            stype < ZTYPEreal and zval_(qh, i) == init_i(qh, stype)):
        return True
    return False


def newstats(qh: UInt64, idx: Int, nextindex_out: IntOut) -> Bool:
    """qh_newstats: True if the zdoc group at idx has a statistic to print; *nextindex the next zdoc."""
    var nextindex = out_addr(nextindex_out)
    var isnew = False
    var start = idx + 1 if stat_type(qh, stat_id(qh, idx)) == zdoc else idx
    var next = Int(i32(qh, STAT + QHSTAT_next))
    var i = start
    while i < next and stat_type(qh, stat_id(qh, i)) != zdoc:
        if not nostatistic(qh, stat_id(qh, i)) and not stat_printed(qh, stat_id(qh, i)):
            isnew = True
        i += 1
    store[Int32](nextindex, Int32(i))
    return isnew


def printallstatistics(qh: UInt64, fp: UInt64, string: UInt64) raises QhullFailure:
    """qh_printallstatistics: all statistics with header string."""
    allstatistics(qh)
    collectstatistics(qh)
    printstatistics(qh, fp, string)
    mem_statistics(qh, fp)


def printstatistics(qh: UInt64, fp: UInt64, string: UInt64) raises QhullFailure:
    """qh_printstatistics: the statistics not yet printed, with header string."""
    var ave = Array[Float64, 1](fill=0)  # ignored
    if i32(qh, QH_num_points) != i32(qh, QH_num_vertices) or zval_(qh, Zpbalance) == 0:
        set_wval(qh, Wpbalance, 0.0)
        set_wval(qh, Wpbalance2, 0.0)
    else:
        set_wval(qh, Wpbalance2, stddev(qh, zval_(qh, Zpbalance), wval_(qh, Wpbalance), wval_(qh, Wpbalance2),
                                        out_ptr(ave)))
    if zval_(qh, Zprocessed) == 0:
        set_wval(qh, Wnewbalance2, 0.0)
    else:
        set_wval(qh, Wnewbalance2, stddev(qh, zval_(qh, Zprocessed), wval_(qh, Wnewbalance),
                                          wval_(qh, Wnewbalance2), out_ptr(ave)))
    fprintf(qh, 9350, cptr(fp), cformat("\n%s\nqhull invoked by: %s | %s\n  %s with options:\n%s\n"), cptr(string), cptr(addr(qh, QH_rbox_command)), cptr(addr(qh, QH_qhull_command)), cformat(VERSION), cptr(addr(qh, QH_qhull_options)))
    fprintf(qh, 9351, cptr(fp), cformat("\nprecision constants:\n %6.2g max. abs. coordinate in the (transformed) input ('Qbd:n')\n %6.2g max. roundoff error for distance computation ('En')\n %6.2g max. roundoff error for angle computations\n %6.2g min. distance for outside points ('Wn')\n %6.2g min. distance for visible facets ('Vn')\n %6.2g max. distance for coplanar facets ('Un')\n %6.2g max. facet width for recomputing centrum and area\n"), Float64(f64(qh, QH_MAXabs_coord)), Float64(f64(qh, QH_DISTround)), Float64(f64(qh, QH_ANGLEround)), Float64(f64(qh, QH_MINoutside)), Float64(f64(qh, QH_MINvisible)), Float64(f64(qh, QH_MAXcoplanar)), Float64(f64(qh, QH_WIDEfacet)))
    if u32(qh, QH_KEEPnearinside):
        fprintf(qh, 9352, cptr(fp), cformat(" %6.2g max. distance for near-inside points\n"), Float64(f64(qh, QH_NEARinside)))
    if f64(qh, QH_premerge_cos) < REALmax / 2:
        fprintf(qh, 9353, cptr(fp), cformat(" %6.2g max. cosine for pre-merge angle\n"), Float64(f64(qh, QH_premerge_cos)))
    if u32(qh, QH_PREmerge):
        fprintf(qh, 9354, cptr(fp), cformat(" %6.2g radius of pre-merge centrum\n"), Float64(f64(qh, QH_premerge_centrum)))
    if f64(qh, QH_postmerge_cos) < REALmax / 2:
        fprintf(qh, 9355, cptr(fp), cformat(" %6.2g max. cosine for post-merge angle\n"), Float64(f64(qh, QH_postmerge_cos)))
    if u32(qh, QH_POSTmerge):
        fprintf(qh, 9356, cptr(fp), cformat(" %6.2g radius of post-merge centrum\n"), Float64(f64(qh, QH_postmerge_centrum)))
    fprintf(qh, 9357, cptr(fp), cformat(" %6.2g max. distance for merging two simplicial facets\n %6.2g max. roundoff error for arithmetic operations\n %6.2g min. denominator for division\n  zero diagonal for Gauss: "), Float64(f64(qh, QH_ONEmerge)), Float64(REALepsilon), Float64(f64(qh, QH_MINdenom)))
    var nearzero = ptr(qh, QH_NEARzero)
    for k in range(Int(i32(qh, QH_hull_dim))):
        fprintf(qh, 9358, cptr(fp), cformat("%6.2e "), Float64(load[Float64](nearzero + UInt64(8 * k))))
    fprintf(qh, 9359, cptr(fp), cformat("\n\n"))
    var i = Array[Int32, 1](fill=0)
    while Int(i[0]) < Int(i32(qh, STAT + QHSTAT_next)):
        printstats(qh, fp, Int(i[0]), out_ptr(i))


def printstatlevel(qh: UInt64, fp: UInt64, id: Int) raises QhullFailure:
    """qh_printstatlevel: one statistic; nothing if id >= ZEND, already printed or at its initial value."""
    if id >= ZEND or stat_printed(qh, id):
        return
    var stype = stat_type(qh, id)
    if stype == zdoc:
        fprintf(qh, 9360, cptr(fp), cformat("%s\n"), cptr(stat_doc(qh, id)))
        return
    if nostatistic(qh, id) or not stat_doc(qh, id):
        return
    store[UInt8](qh + UInt64(STAT + QHSTAT_printed + id), 1)
    var count = stat_count(qh, id)
    if count != -1 and count_i(qh, id) == 0:
        fprintf(qh, 9361, cptr(fp), cformat(" *0 cnt*"))
    elif stype >= ZTYPEreal and count == -1:
        fprintf(qh, 9362, cptr(fp), cformat("%7.2g"), Float64(wval_(qh, id)))
    elif stype >= ZTYPEreal and count != -1:
        fprintf(qh, 9363, cptr(fp), cformat("%7.2g"), Float64(wval_(qh, id) / Float64(count_i(qh, id))))
    elif stype < ZTYPEreal and count == -1:
        fprintf(qh, 9364, cptr(fp), cformat("%7d"), Int32(zval_(qh, id)))
    elif stype < ZTYPEreal and count != -1:
        fprintf(qh, 9365, cptr(fp), cformat("%7.3g"), Float64(Float64(zval_(qh, id)) / Float64(count_i(qh, id))))
    fprintf(qh, 9366, cptr(fp), cformat(" %s\n"), cptr(stat_doc(qh, id)))


def printstats(qh: UInt64, fp: UInt64, idx: Int, nextindex_out: MaybeInt) raises QhullFailure:
    """qh_printstats: the statistics of the zdoc group at idx; *nextindex (if not NULL) the next zdoc."""
    var nextindex = out_addr(nextindex_out)
    var nexti = Array[Int32, 1](fill=0)
    if newstats(qh, idx, out_ptr(nexti)):
        fprintf(qh, 9367, cptr(fp), cformat("\n"))
        for j in range(idx, Int(nexti[0])):
            printstatlevel(qh, fp, stat_id(qh, j))
    if nextindex:
        store[Int32](nextindex, nexti[0])


def stddev(qh: UInt64, num: Int32, tot: Float64, tot2: Float64, ave_out: RealOut) raises QhullFailure -> Float64:
    """qh_stddev: the r.m.s. deviation (tot2 the sum of squares) and in *ave the average."""
    var ave = out_addr(ave_out)
    if num <= 0:
        fprintf(qh, 7101, cptr(ptr(qh, QH_ferr)), cformat("qhull warning (qh_stddev): expecting num > 0.  Got num %d, tot %4.4g, tot2 %4.4g.  Returning 0.0\n"), Int32(num), Float64(tot), Float64(tot2))
        return 0.0
    var average = tot / Float64(num)
    store[Float64](ave, average)
    return sqrt(abs(tot2 / Float64(num) - average * average))

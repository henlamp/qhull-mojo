# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Quickhull construction, horizon and partition steps from libqhull_r.c."""
from qhull_errors import QhullFailure
from cstdio import cptr, cformat
from std.collections import Array
from std.ffi import external_call
from std.math import floor
from raw import load, store
from qhull import cstr, errexit, f64, fprintf, i32, ptr, set_f64, set_i32, set_ptr, set_u32, u32, \
    flag, set_flag, out_ptr, out_at, out_addr, IntOut, SetOut, QHMEM_ISTRACING, QHMEM_TEMPSTACK
from qhull_layout import *
from qhull_geom import dist_outside, distplane_value, facet_id, ferr, findbest, findbestnew, first_, getangle, getid_, is_true, \
    pointid, point_id, qh_IDnone
from qhull_global import freebuild, option
from qhull_geom2 import detmaxoutside, inthresholds, joggleinput, outerinner, vertex_bestdist
from qhull_merge import all_vertexmerges, checkzero, freemergesets, getpinchedmerges, initmergesets, postmerge, \
    premerge, DIMreduceBuild
from qhull_poly import ALL, NOT_ALL, appendfacet, bool_u32, delfacet, deletevisible, delvertex, getreplacement, \
    makenewplanes, matchnewfacets, removefacet, attachnewfacets, tracing, update_vertexneighbors_cone, vertex_id
from qhull_poly2 import ALGORITHMfault, check_maxout, checkconvex, checklists, checkpolygon, findgood, \
    furthestnext, furthestout, initbuild, makenewfacets, nearcoplanar, outcoplanar, prependfacet, printlists, \
    qh_RESETvisible, resetlists
from qhull_random import RANDOM_MAX, random_int
from qhull_set import elem_addr, return_size, set_append, set_append2ndlast, set_dellast, set_delnth, set_free, \
    set_last, set_new, set_size, set_temp, set_tempfree, set_truncate
from qhull_stat import INT_MAX, INT_MIN, addr, set_wval, set_zval, wadd_, wmax_, zadd_, zinc_, zmax_, zval_
from qhull_user import errprint, printfacetlist

# libqhull_r.h / user_r.h constants
comptime RATIOtrypinched: Float64 = 4.0  # qh_RATIOtrypinched
comptime JOGGLEmaxretry: Int32 = 50  # qh_JOGGLEmaxretry
comptime SECticks: Float64 = 1000000.0  # qh_SECticks (CLOCKS_PER_SEC)
comptime ISnewfacets: UInt32 = 1  # qh_ISnewfacets
comptime TM_sec = 0  # struct tm
comptime TM_min = 4
comptime TM_hour = 8


@inline(.always)
def cpu_clock() -> UInt64:
    return UInt64(external_call["clock", Int64]())


@inline(.always)
def joggled(qh: UInt64) -> Bool:
    return f64(qh, QH_JOGGLEmax) < REALmax / 2


@inline(.always)
def half_int(value: UInt32) -> Int32:
    """(int)value/2: the bits as int, divided toward zero."""
    var v = value.cast[DType.int32]()
    return -((-v) // 2) if v < 0 else v // 2


def qhull(qh: UInt64) raises QhullFailure:
    """qh_qhull: computes the convex hull of qh.first_point (after qh_init_B)."""
    var numoutside = Array[Int32, 1](fill=0)
    set_ptr(qh, QH_hulltime, cpu_clock())
    if i32(qh, QH_RERUN) != 0 or joggled(qh):
        build_withrestart(qh)
    else:
        initbuild(qh)
        buildhull(qh)
    if not i32(qh, QH_STOPadd) and not i32(qh, QH_STOPcone) and not i32(qh, QH_STOPpoint):
        if is_true(qh, QH_ZEROall_ok) and not is_true(qh, QH_TESTvneighbors) and is_true(qh, QH_MERGEexact):
            _ = checkzero(qh, ALL)
        if is_true(qh, QH_ZEROall_ok) and not is_true(qh, QH_TESTvneighbors) and not is_true(qh, QH_WAScoplanar):
            if tracing(qh, 2):
                fprintf(qh, 2055, cptr(ferr(qh)), cformat("qh_qhull: all facets are clearly convex and no coplanar points.  Post-merging and check of maxout not needed.\n"))
            set_u32(qh, QH_DOcheckmax, 0)
        else:
            initmergesets(qh)
            if is_true(qh, QH_MERGEexact) or (i32(qh, QH_hull_dim) > DIMreduceBuild and is_true(qh, QH_PREmerge)):
                postmerge(qh, cstr("First post-merge"), f64(qh, QH_premerge_centrum), f64(qh, QH_premerge_cos),
                          UInt32(0) if is_true(qh, QH_POSTmerge) else u32(qh, QH_TESTvneighbors))
            elif not is_true(qh, QH_POSTmerge) and is_true(qh, QH_TESTvneighbors):
                postmerge(qh, cstr("For testing vertex neighbors"), f64(qh, QH_premerge_centrum),
                          f64(qh, QH_premerge_cos), UInt32(1))
            if is_true(qh, QH_POSTmerge):
                postmerge(qh, cstr("For post-merging"), f64(qh, QH_postmerge_centrum), f64(qh, QH_postmerge_cos),
                          u32(qh, QH_TESTvneighbors))
            if ptr(qh, QH_visible_list) == ptr(qh, QH_facet_list):
                set_u32(qh, QH_findbestnew, 1)
                partitionvisible(qh, NOT_ALL, out_ptr(numoutside))
                set_u32(qh, QH_findbestnew, 0)
                deletevisible(qh)
                resetlists(qh, UInt32(0), qh_RESETvisible)
            all_vertexmerges(qh, -1, UInt64(0), out_at[UInt64](0))
            freemergesets(qh)
        if i32(qh, QH_TRACEpoint) == qh_IDunknown and i32(qh, QH_TRACElevel) > i32(qh, QH_IStracing):
            set_i32(qh, QH_IStracing, i32(qh, QH_TRACElevel))
            fprintf(qh, 2112, cptr(ferr(qh)), cformat("qh_qhull: finished qh_buildhull and qh_postmerge, start tracing (TP-1)\n"))
        if is_true(qh, QH_DOcheckmax):
            if i32(qh, QH_REPORTfreq) != 0:
                buildtracing(qh, UInt64(0), UInt64(0))
                fprintf(qh, 8115, cptr(ferr(qh)), cformat("\nTesting all coplanar points.\n"))
            check_maxout(qh)
        if is_true(qh, QH_KEEPnearinside) and not is_true(qh, QH_maxoutdone):
            nearcoplanar(qh)
    if set_size(qh, ptr(qh, QHMEM_TEMPSTACK)) != 0:
        fprintf(qh, 6164, cptr(ferr(qh)), cformat("qhull internal error (qh_qhull): temporary sets not empty(%d) at end of Qhull\n"), Int32(set_size(qh, ptr(qh, QHMEM_TEMPSTACK))))
        errexit(qh, qh_ERRqhull)
    set_ptr(qh, QH_hulltime, cpu_clock() - ptr(qh, QH_hulltime))
    set_u32(qh, QH_QHULLfinished, 1)
    if tracing(qh, 1):
        fprintf(qh, 1036, cptr(ferr(qh)), cformat("Qhull: algorithm completed\n"))


def addpoint(qh: UInt64, furthest: UInt64, facet_in: UInt64, checkdist: Bool) raises QhullFailure -> Bool:
    """qh_addpoint: adds point furthest (above facet) to the hull; False if the user requested an early
    termination."""
    var facet = facet_in
    var dist = Array[Float64, 1](fill=0)
    var pbalance: Float64
    var replacefacet = Array[UInt64, 1](fill=0)
    var isoutside = Array[UInt32, 1](fill=0)
    var numpart = Array[Int32, 1](fill=0)
    var numpoints = Array[Int32, 1](fill=0)
    var goodvisible = Array[Int32, 1](fill=0)
    var goodhorizon = Array[Int32, 1](fill=0)
    var apexpointid: Int32
    set_u32(qh, QH_maxoutdone, 0)
    if point_id(qh, furthest) == qh_IDunknown:
        set_append(qh, out_at[UInt64](qh + UInt64(QH_other_points)), furthest)
    if not facet:
        fprintf(qh, 6213, cptr(ferr(qh)), cformat("qhull internal error (qh_addpoint): NULL facet.  Need to call qh_findbestfacet first\n"))
        errexit(qh, qh_ERRqhull)
    detmaxoutside(qh)
    if checkdist:
        facet = findbest(qh, furthest, facet, NOT_ALL, UInt32(0), UInt32(0), out_ptr(dist), out_ptr(isoutside),
                         out_ptr(numpart))
        zadd_(qh, Zpartition, numpart[0])
        if not isoutside[0]:
            zinc_(qh, Znotmax)
            set_flag(facet, FACET_notfurthest_BIT, True)
            partitioncoplanar(qh, furthest, facet, out_addr(out_ptr(dist)), u32(qh, QH_findbestnew))
            return True
    buildtracing(qh, furthest, facet)
    if i32(qh, QH_STOPpoint) < 0 and i32(qh, QH_furthest_id) == -i32(qh, QH_STOPpoint) - 1:
        set_flag(facet, FACET_notfurthest_BIT, True)
        return False
    findhorizon(qh, furthest, facet, out_ptr(goodvisible), out_ptr(goodhorizon))
    if is_true(qh, QH_ONLYgood) and not is_true(qh, QH_GOODclosest) and not (goodvisible[0] + goodhorizon[0]):
        zinc_(qh, Znotgood)
        set_flag(facet, FACET_notfurthest_BIT, True)
        resetlists(qh, UInt32(0), qh_RESETvisible)
        return True
    var apex = buildcone(qh, furthest, facet, goodhorizon[0], out_ptr(replacefacet))
    if not apex:
        if is_true(qh, QH_ONLYgood):
            return True
        if replacefacet[0]:
            var retry = i32(qh, QH_retry_addpoint)
            set_i32(qh, QH_retry_addpoint, retry + 1)
            if retry >= i32(qh, QH_num_vertices):
                fprintf(qh, 6296, cptr(ferr(qh)), cformat("qhull internal error (qh_addpoint): infinite loop (%d retries) of merging pinched vertices due to dupridge for point p%d, facet f%d, and %d vertices\n"), Int32(i32(qh, QH_retry_addpoint)), Int32(pointid(qh, furthest)), Int32(facet_id(facet)), Int32(i32(qh, QH_num_vertices)))
                errexit(qh, qh_ERRqhull, facet)
            return addpoint(qh, furthest, replacefacet[0], True)
        set_i32(qh, QH_retry_addpoint, 0)
        return True
    if i32(qh, QH_retry_addpoint) != 0:
        zinc_(qh, Zretryadd)
        zadd_(qh, Zretryaddtot, i32(qh, QH_retry_addpoint))
        zmax_(qh, Zretryaddmax, i32(qh, QH_retry_addpoint))
        set_i32(qh, QH_retry_addpoint, 0)
    apexpointid = point_id(qh, ptr(apex, VERTEX_point))
    zinc_(qh, Zprocessed)
    if i32(qh, QH_STOPcone) != 0 and i32(qh, QH_furthest_id) == i32(qh, QH_STOPcone) - 1:
        set_flag(facet, FACET_notfurthest_BIT, True)
        return False
    set_u32(qh, QH_findbestnew, 0)
    if is_true(qh, QH_PREmerge) or is_true(qh, QH_MERGEexact):
        initmergesets(qh)
        premerge(qh, apexpointid, f64(qh, QH_premerge_centrum), f64(qh, QH_premerge_cos))
        if zval_(qh, Ztotmerge) > 50:
            set_u32(qh, QH_findbestnew, 1)
        else:
            var newfacet = ptr(qh, QH_newfacet_list)
            while newfacet and ptr(newfacet, FACET_next):
                if not flag(newfacet, FACET_simplicial_BIT):
                    set_u32(qh, QH_findbestnew, 1)
                    break
                newfacet = ptr(newfacet, FACET_next)
    elif is_true(qh, QH_BESToutside):
        set_u32(qh, QH_findbestnew, 1)
    if i32(qh, QH_IStracing) >= 4:
        checkpolygon(qh, ptr(qh, QH_visible_list))
    partitionvisible(qh, NOT_ALL, out_ptr(numpoints))
    set_u32(qh, QH_findbestnew, 0)
    set_u32(qh, QH_findbest_notsharp, 0)
    zinc_(qh, Zpbalance)
    pbalance = Float64(numpoints[0]) - Float64(i32(qh, QH_hull_dim)) \
        * Float64(i32(qh, QH_num_points) - i32(qh, QH_num_vertices)) / Float64(i32(qh, QH_num_vertices))
    wadd_(qh, Wpbalance, pbalance)
    wadd_(qh, Wpbalance2, pbalance * pbalance)
    deletevisible(qh)
    zmax_(qh, Zmaxvertex, i32(qh, QH_num_vertices))
    set_u32(qh, QH_NEWfacets, 0)
    if i32(qh, QH_IStracing) >= 4:
        if i32(qh, QH_num_facets) < 200:
            printlists(qh)
        printfacetlist(qh, ptr(qh, QH_newfacet_list), UInt64(0), ALL)
        checkpolygon(qh, ptr(qh, QH_facet_list))
    elif is_true(qh, QH_CHECKfrequently):
        if i32(qh, QH_num_facets) < 1000:
            checkpolygon(qh, ptr(qh, QH_facet_list))
        else:
            checkpolygon(qh, ptr(qh, QH_newfacet_list))
    if (i32(qh, QH_STOPpoint) > 0 and i32(qh, QH_furthest_id) == i32(qh, QH_STOPpoint) - 1
            and set_size(qh, ptr(qh, QH_vertex_mergeset)) > 0):
        return False
    resetlists(qh, UInt32(1), qh_RESETvisible)
    if ptr(qh, QH_facet_mergeset):
        all_vertexmerges(qh, apexpointid, UInt64(0), out_at[UInt64](0))
        freemergesets(qh)
    if i32(qh, QH_STOPpoint) > 0 and i32(qh, QH_furthest_id) == i32(qh, QH_STOPpoint) - 1:
        return False
    if tracing(qh, 2):
        fprintf(qh, 2056, cptr(ferr(qh)), cformat("qh_addpoint: added p%d to convex hull with point balance %2.2g\n"), Int32(pointid(qh, furthest)), Float64(pbalance))
    return True


def build_withrestart(qh: UInt64) raises QhullFailure:
    build_withrestart_begin(qh)
    var restart: Int32 = 0
    while True:
        try:
            if not build_withrestart_step(qh, restart):
                break
            restart = 0
        except failure:
            if not failure.restart:
                raise failure
            restart = failure.code
    build_withrestart_end(qh)


def build_withrestart_begin(qh: UInt64):
    set_u32(qh, QH_ALLOWrestart, 1)


def build_withrestart_step(qh: UInt64, restart: Int32) raises QhullFailure -> Bool:
    """Run one build attempt, restoring restart state when needed."""
    if restart:
        set_i32(qh, QH_last_errcode, qh_ERRnone)
        zinc_(qh, Zretry)
        wmax_(qh, Wretrymax, f64(qh, QH_JOGGLEmax))
        set_i32(qh, QH_STOPcone, qh_IDunknown)
        var vertexp = first_(ptr(qh, QH_del_vertices))
        while vertexp and load[UInt64](vertexp):
            var vertex = load[UInt64](vertexp)
            vertexp += 8
            if ptr(vertex, VERTEX_point) and not flag(vertex, VERTEX_partitioned_BIT):
                set_flag(vertex, VERTEX_partitioned_BIT, True)
    if i32(qh, QH_RERUN) == 0 and joggled(qh):
        if i32(qh, QH_build_cnt) > JOGGLEmaxretry:
            fprintf(qh, 6229, cptr(ferr(qh)), cformat("qhull input error: %d attempts to construct a convex hull with joggled input.  Increase joggle above 'QJ%2.2g' or modify qh_JOGGLE... parameters in user_r.h\n"), Int32(i32(qh, QH_build_cnt)), Float64(f64(qh, QH_JOGGLEmax)))
            errexit(qh, qh_ERRinput)
        if i32(qh, QH_build_cnt) != 0 and not restart:
            return False
    elif i32(qh, QH_build_cnt) != 0 and i32(qh, QH_build_cnt) >= i32(qh, QH_RERUN):
        return False
    set_i32(qh, QH_STOPcone, 0)
    freebuild(qh, UInt32(1))
    set_i32(qh, QH_build_cnt, i32(qh, QH_build_cnt) + 1)
    if i32(qh, QH_qhull_optionsiz) == 0:
        set_i32(qh, QH_qhull_optionsiz, Int32(external_call["strlen", UInt64](qh + UInt64(QH_qhull_options))))
    else:
        store[UInt8](qh + UInt64(QH_qhull_options) + UInt64(Int(i32(qh, QH_qhull_optionsiz))), 0)
        set_i32(qh, QH_qhull_optionlen, qh_OPTIONline)
    option(qh, cstr("_run"), out_at[Int32](qh + UInt64(QH_build_cnt)), out_at[Float64](0))
    if i32(qh, QH_build_cnt) == i32(qh, QH_RERUN):
        set_i32(qh, QH_IStracing, i32(qh, QH_TRACElastrun))
        if (i32(qh, QH_TRACEpoint) != qh_IDnone or f64(qh, QH_TRACEdist) < REALmax / 2
                or is_true(qh, QH_TRACEmerge)):
            set_i32(qh, QH_TRACElevel, i32(qh, QH_IStracing) if i32(qh, QH_IStracing) != 0 else 3)
            set_i32(qh, QH_IStracing, 0)
        set_i32(qh, QHMEM_ISTRACING, i32(qh, QH_IStracing))
    if joggled(qh):
        joggleinput(qh)
    initbuild(qh)
    buildhull(qh)
    if joggled(qh) and not is_true(qh, QH_MERGING):
        checkconvex(qh, ptr(qh, QH_facet_list), ALGORITHMfault)
    return True


def build_withrestart_end(qh: UInt64):
    set_u32(qh, QH_ALLOWrestart, 0)


def buildcone(qh: UInt64, furthest: UInt64, facet: UInt64, goodhorizon: Int32, retryfacet: SetOut) raises QhullFailure -> UInt64:
    """qh_buildcone: builds the cone of new facets from furthest to the horizon; returns the apex, or NULL
    (with *retryfacet if merging pinched vertices will resolve a dupridge)."""
    retryfacet[] = 0
    set_u32(qh, QH_first_newfacet, u32(qh, QH_facet_id))
    set_u32(qh, QH_NEWtentative, bool_u32(is_true(qh, QH_MERGEpinched) or is_true(qh, QH_ONLYgood)))
    var apex = makenewfacets(qh, furthest)
    var numnew = Int32(u32(qh, QH_facet_id) - u32(qh, QH_first_newfacet))
    var newbalance = Float64(numnew) - Float64(i32(qh, QH_num_facets) - i32(qh, QH_num_visible)) \
        * Float64(i32(qh, QH_hull_dim)) / Float64(i32(qh, QH_num_vertices))
    if is_true(qh, QH_ONLYgood):
        if not buildcone_onlygood(qh, apex, goodhorizon):
            set_flag(facet, FACET_notfurthest_BIT, True)
            return 0
    elif is_true(qh, QH_MERGEpinched):
        if buildcone_mergepinched(qh, apex, facet, retryfacet):
            return 0
    else:
        _ = matchnewfacets(qh)
        makenewplanes(qh)
        update_vertexneighbors_cone(qh)
    wadd_(qh, Wnewbalance, newbalance)
    wadd_(qh, Wnewbalance2, newbalance * newbalance)
    if tracing(qh, 2):
        fprintf(qh, 2067, cptr(ferr(qh)), cformat("qh_buildcone: created %d newfacets for p%d(v%d) new facet balance %2.2g\n"), Int32(numnew), Int32(pointid(qh, furthest)), Int32(vertex_id(apex)), Float64(newbalance))
    return apex


def buildcone_mergepinched(qh: UInt64, apex: UInt64, facet: UInt64, retryfacet: SetOut) raises QhullFailure -> Bool:
    """qh_buildcone_mergepinched: merges pinched vertices of wide dupridges instead of building the cone;
    True if the new facets were deleted."""
    var iscoplanar = Array[UInt32, 1](fill=0)
    retryfacet[] = 0
    var maxdupdist = matchnewfacets(qh)
    if maxdupdist > RATIOtrypinched * f64(qh, QH_ONEmerge):
        if i32(qh, QH_IStracing) >= 4 and i32(qh, QH_num_facets) < 1000:
            printlists(qh)
        initmergesets(qh)
        if getpinchedmerges(qh, apex, maxdupdist, out_ptr(iscoplanar)):
            var newfacet = ptr(qh, QH_newfacet_list)
            while newfacet and ptr(newfacet, FACET_next):
                var nextfacet = ptr(newfacet, FACET_next)
                delfacet(qh, newfacet)
                newfacet = nextfacet
            var apexpoint = ptr(apex, VERTEX_point)
            var apexpointid = point_id(qh, apexpoint)
            delvertex(qh, apex)
            resetlists(qh, UInt32(0), qh_RESETvisible)
            if iscoplanar[0]:
                zinc_(qh, Zpinchedapex)
                set_flag(facet, FACET_notfurthest_BIT, True)
                partitioncoplanar(qh, apexpoint, facet, UInt64(0), u32(qh, QH_findbestnew))
            else:
                all_vertexmerges(qh, apexpointid, facet, retryfacet)
            freemergesets(qh)
            return True
        freemergesets(qh)
    attachnewfacets(qh)
    makenewplanes(qh)
    update_vertexneighbors_cone(qh)
    return False


def buildcone_onlygood(qh: UInt64, apex: UInt64, goodhorizon: Int32) raises QhullFailure -> Bool:
    """qh_buildcone_onlygood: for qh.ONLYgood, keeps the cone only if a new facet is good."""
    makenewplanes(qh)
    if findgood(qh, ptr(qh, QH_newfacet_list), goodhorizon) == 0:
        if not is_true(qh, QH_GOODclosest):
            var newfacet = ptr(qh, QH_newfacet_list)
            while newfacet and ptr(newfacet, FACET_next):
                var nextfacet = ptr(newfacet, FACET_next)
                delfacet(qh, newfacet)
                newfacet = nextfacet
            delvertex(qh, apex)
            resetlists(qh, UInt32(0), qh_RESETvisible)
            zinc_(qh, Znotgoodnew)
            return False
    attachnewfacets(qh)
    _ = matchnewfacets(qh)
    update_vertexneighbors_cone(qh)
    return True


def buildhull(qh: UInt64) raises QhullFailure:
    """qh_buildhull: adds the furthest outside points one by one to the initial hull."""
    var facet = Array[UInt64, 1](fill=0)
    var furthest: UInt64
    if tracing(qh, 1):
        fprintf(qh, 1037, cptr(ferr(qh)), cformat("qh_buildhull: start build hull\n"))
    var f = ptr(qh, QH_facet_list)
    while f and ptr(f, FACET_next):
        if flag(f, FACET_visible_BIT) or flag(f, FACET_newfacet_BIT):
            fprintf(qh, 6165, cptr(ferr(qh)), cformat("qhull internal error (qh_buildhull): visible or new facet f%d in facet list\n"), Int32(facet_id(f)))
            errexit(qh, qh_ERRqhull, f)
        f = ptr(f, FACET_next)
    var vertex = ptr(qh, QH_vertex_list)
    while vertex and ptr(vertex, VERTEX_next):
        if flag(vertex, VERTEX_newfacet_BIT):
            fprintf(qh, 6166, cptr(ferr(qh)), cformat("qhull internal error (qh_buildhull): new vertex f%d in vertex list\n"), Int32(vertex_id(vertex)))
            errprint(qh, cstr("ERRONEOUS"), UInt64(0), UInt64(0), UInt64(0), vertex)
            errexit(qh, qh_ERRqhull)
        var id = point_id(qh, ptr(vertex, VERTEX_point))
        if ((i32(qh, QH_STOPpoint) > 0 and id == i32(qh, QH_STOPpoint) - 1)
                or (i32(qh, QH_STOPpoint) < 0 and id == -i32(qh, QH_STOPpoint) - 1)
                or (i32(qh, QH_STOPcone) > 0 and id == i32(qh, QH_STOPcone) - 1)):
            if tracing(qh, 1):
                fprintf(qh, 1038, cptr(ferr(qh)), cformat("qh_buildhull: stop point or cone P%d in initial hull\n"), Int32(id))
            return
        vertex = ptr(vertex, VERTEX_next)
    set_ptr(qh, QH_facet_next, ptr(qh, QH_facet_list))
    while True:
        furthest = nextfurthest(qh, out_ptr(facet))
        if not furthest:
            break
        set_i32(qh, QH_num_outside, i32(qh, QH_num_outside) - 1)
        if (i32(qh, QH_STOPadd) > 0
                and i32(qh, QH_num_vertices) - i32(qh, QH_hull_dim) - 1 >= i32(qh, QH_STOPadd) - 1):
            if tracing(qh, 1):
                fprintf(qh, 1059, cptr(ferr(qh)), cformat("qh_buildhull: stop after adding %d vertices\n"), Int32(i32(qh, QH_STOPadd) - 1))
            return
        if not addpoint(qh, furthest, facet[0], is_true(qh, QH_ONLYmax)):
            break
    if is_true(qh, QH_NARROWhull):
        outcoplanar(qh)
    if i32(qh, QH_num_outside) != 0 and not furthest:
        fprintf(qh, 6167, cptr(ferr(qh)), cformat("qhull internal error (qh_buildhull): %d outside points were never processed.\n"), Int32(i32(qh, QH_num_outside)))
        errexit(qh, qh_ERRqhull)
    if tracing(qh, 1):
        fprintf(qh, 1039, cptr(ferr(qh)), cformat("qh_buildhull: completed the hull construction\n"))


def local_tm() -> UInt64:
    """localtime(time()): the address of the struct tm."""
    var timedata = Array[Int64, 1](fill=0)
    _ = external_call["time", Int64](out_ptr(timedata))
    return external_call["localtime", UInt64](out_ptr(timedata))


def buildtracing(qh: UInt64, furthest: UInt64, facet: UInt64) raises QhullFailure:
    """qh_buildtracing: traces and reports the progress of qh_addpoint and resets the visit ids."""
    var dist: Float64
    var cpu: Float64
    var total: Int32
    set_u32(qh, QH_old_randomdist, u32(qh, QH_RANDOMdist))
    set_u32(qh, QH_RANDOMdist, 0)
    if not furthest:
        var tp = local_tm()
        cpu = Float64(cpu_clock()) - Float64(ptr(qh, QH_hulltime))
        cpu /= SECticks
        total = zval_(qh, Ztotmerge) - zval_(qh, Zcyclehorizon) + zval_(qh, Zcyclefacettot)
        fprintf(qh, 8118, cptr(ferr(qh)), cformat("\nAt %02d:%02d:%02d & %2.5g CPU secs, qhull has created %d facets and merged %d.\n The current hull contains %d facets and %d vertices.  Last point was p%d\n"), Int32(load[Int32](tp + TM_hour)), Int32(load[Int32](tp + TM_min)), Int32(load[Int32](tp + TM_sec)), Float64(cpu), Int32(u32(qh, QH_facet_id) - 1), Int32(total), Int32(i32(qh, QH_num_facets)), Int32(i32(qh, QH_num_vertices)), Int32(i32(qh, QH_furthest_id)))
        return
    var furthestid = point_id(qh, furthest)
    if i32(qh, QH_TRACEpoint) == furthestid:
        if tracing(qh, 1):
            fprintf(qh, 1053, cptr(ferr(qh)), cformat("qh_buildtracing: start trace T%d for point TP%d above facet f%d\n"), Int32(i32(qh, QH_TRACElevel)), Int32(furthestid), Int32(facet_id(facet)))
        set_i32(qh, QH_IStracing, i32(qh, QH_TRACElevel))
        set_i32(qh, QHMEM_ISTRACING, i32(qh, QH_TRACElevel))
    elif i32(qh, QH_TRACEpoint) != qh_IDnone and f64(qh, QH_TRACEdist) < REALmax / 2:
        set_i32(qh, QH_IStracing, 0)
        set_i32(qh, QHMEM_ISTRACING, 0)
    if (i32(qh, QH_REPORTfreq) != 0
            and u32(qh, QH_facet_id) - 1 > UInt32(i32(qh, QH_lastreport)) + UInt32(i32(qh, QH_REPORTfreq))):
        set_i32(qh, QH_lastreport, Int32(u32(qh, QH_facet_id) - 1))
        var tp = local_tm()
        cpu = Float64(cpu_clock()) - Float64(ptr(qh, QH_hulltime))
        cpu /= SECticks
        total = zval_(qh, Ztotmerge) - zval_(qh, Zcyclehorizon) + zval_(qh, Zcyclefacettot)
        zinc_(qh, Zdistio)
        dist = distplane_value(qh, furthest, facet)
        fprintf(qh, 8119, cptr(ferr(qh)), cformat("\nAt %02d:%02d:%02d & %2.5g CPU secs, qhull has created %d facets and merged %d.\n The current hull contains %d facets and %d vertices.  There are %d\n outside points.  Next is point p%d(v%d), %2.2g above f%d.\n"), Int32(load[Int32](tp + TM_hour)), Int32(load[Int32](tp + TM_min)), Int32(load[Int32](tp + TM_sec)), Float64(cpu), Int32(u32(qh, QH_facet_id) - 1), Int32(total), Int32(i32(qh, QH_num_facets)), Int32(i32(qh, QH_num_vertices)), Int32(i32(qh, QH_num_outside) + 1), Int32(furthestid), Int32(u32(qh, QH_vertex_id)), Float64(dist), Int32(getid_(facet)))
    elif i32(qh, QH_IStracing) >= 1:
        cpu = Float64(cpu_clock()) - Float64(ptr(qh, QH_hulltime))
        cpu /= SECticks
        dist = distplane_value(qh, furthest, facet)
        fprintf(qh, 1049, cptr(ferr(qh)), cformat("qh_addpoint: add p%d(v%d) %2.2g above f%d to hull of %d facets, %d merges, %d outside at %4.4g CPU secs.  Previous p%d(v%d) delta %4.4g CPU, %d facets, %d merges, %d hyperplanes, %d distplanes, %d retries\n"), Int32(furthestid), Int32(u32(qh, QH_vertex_id)), Float64(dist), Int32(getid_(facet)), Int32(i32(qh, QH_num_facets)), Int32(zval_(qh, Ztotmerge)), Int32(i32(qh, QH_num_outside) + 1), Float64(cpu), Int32(i32(qh, QH_furthest_id)), Int32(u32(qh, QH_vertex_id) - 1), Float64(cpu - f64(qh, QH_lastcpu)), Int32(i32(qh, QH_num_facets) - i32(qh, QH_lastfacets)), Int32(zval_(qh, Ztotmerge) - i32(qh, QH_lastmerges)), Int32(zval_(qh, Zsetplane) - i32(qh, QH_lastplanes)), Int32(zval_(qh, Zdistplane) - i32(qh, QH_lastdist)), Int32(i32(qh, QH_retry_addpoint)))
        set_f64(qh, QH_lastcpu, cpu)
        set_i32(qh, QH_lastfacets, i32(qh, QH_num_facets))
        set_i32(qh, QH_lastmerges, zval_(qh, Ztotmerge))
        set_i32(qh, QH_lastplanes, zval_(qh, Zsetplane))
        set_i32(qh, QH_lastdist, zval_(qh, Zdistplane))
    zmax_(qh, Zvisit2max, half_int(u32(qh, QH_visit_id)))
    if u32(qh, QH_visit_id) > UInt32(INT_MAX):
        zinc_(qh, Zvisit)
        if not checklists(qh, ptr(qh, QH_facet_list)):
            fprintf(qh, 6370, cptr(ferr(qh)), cformat("qhull internal error: qh_checklists failed on reset of qh.visit_id %u\n"), UInt32(u32(qh, QH_visit_id)))
            errexit(qh, qh_ERRqhull)
        set_u32(qh, QH_visit_id, 0)
        var f = ptr(qh, QH_facet_list)
        while f and ptr(f, FACET_next):
            set_u32(f, FACET_visitid, 0)
            f = ptr(f, FACET_next)
    zmax_(qh, Zvvisit2max, half_int(u32(qh, QH_vertex_visit)))
    if u32(qh, QH_vertex_visit) > UInt32(INT_MAX):
        zinc_(qh, Zvvisit)
        if u32(qh, QH_visit_id) != 0 and not checklists(qh, ptr(qh, QH_facet_list)):
            fprintf(qh, 6371, cptr(ferr(qh)), cformat("qhull internal error: qh_checklists failed on reset of qh.vertex_visit %u\n"), UInt32(u32(qh, QH_vertex_visit)))
            errexit(qh, qh_ERRqhull)
        set_u32(qh, QH_vertex_visit, 0)
        var vertex = ptr(qh, QH_vertex_list)
        while vertex and ptr(vertex, VERTEX_next):
            set_u32(vertex, VERTEX_visitid, 0)
            vertex = ptr(vertex, VERTEX_next)
    set_i32(qh, QH_furthest_id, furthestid)
    set_u32(qh, QH_RANDOMdist, u32(qh, QH_old_randomdist))


def errexit2(qh: UInt64, exitcode: Int32, facet: UInt64, otherfacet: UInt64) raises QhullFailure:
    """qh_errexit2: reports facet and otherfacet, then qh_errexit."""
    set_ptr(qh, QH_tracefacet, 0)
    set_ptr(qh, QH_traceridge, 0)
    set_ptr(qh, QH_tracevertex, 0)
    errprint(qh, cstr("ERRONEOUS"), facet, otherfacet, UInt64(0), UInt64(0))
    errexit(qh, exitcode)


def findhorizon(qh: UInt64, point: UInt64, facet: UInt64, goodvisible: IntOut, goodhorizon: IntOut) raises QhullFailure:
    """qh_findhorizon: the visible facets of point (qh.visible_list) and the horizon facets around them."""
    var numhorizon: Int32 = 0
    var coplanar: Int32 = 0
    var dist: Float64 = 0
    if tracing(qh, 1):
        fprintf(qh, 1040, cptr(ferr(qh)), cformat("qh_findhorizon: find horizon for point p%d facet f%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)))
    goodvisible[] = 0
    goodhorizon[] = 0
    zinc_(qh, Ztotvisible)
    removefacet(qh, facet)
    appendfacet(qh, facet)
    set_i32(qh, QH_num_visible, 1)
    if flag(facet, FACET_good_BIT):
        goodvisible[] += 1
    set_ptr(qh, QH_visible_list, facet)
    set_flag(facet, FACET_visible_BIT, True)
    set_ptr(facet, FACET_f, 0)
    if i32(qh, QH_IStracing) >= 4:
        errprint(qh, cstr("visible"), facet, UInt64(0), UInt64(0), UInt64(0))
    set_u32(qh, QH_visit_id, u32(qh, QH_visit_id) + 1)
    var visible = ptr(qh, QH_visible_list)
    while visible and flag(visible, FACET_visible_BIT):
        if flag(visible, FACET_tricoplanar_BIT) and not is_true(qh, QH_TRInormals):
            fprintf(qh, 6230, cptr(ferr(qh)), cformat("qhull internal error (qh_findhorizon): does not work for tricoplanar facets.  Use option 'Q11'\n"))
            errexit(qh, qh_ERRqhull, visible)
        if set_size(qh, ptr(visible, FACET_neighbors)) == 0:
            fprintf(qh, 6295, cptr(ferr(qh)), cformat("qhull internal error (qh_findhorizon): visible facet f%d does not have neighbors\n"), Int32(facet_id(visible)))
            errexit(qh, qh_ERRqhull, visible)
        set_u32(visible, FACET_visitid, u32(qh, QH_visit_id))
        var neighborp = first_(ptr(visible, FACET_neighbors))
        while neighborp and load[UInt64](neighborp):
            var neighbor = load[UInt64](neighborp)
            neighborp += 8
            if u32(neighbor, FACET_visitid) == u32(qh, QH_visit_id):
                continue
            set_u32(neighbor, FACET_visitid, u32(qh, QH_visit_id))
            zinc_(qh, Znumvisibility)
            dist = distplane_value(qh, point, neighbor)
            if dist > f64(qh, QH_MINvisible):
                zinc_(qh, Ztotvisible)
                removefacet(qh, neighbor)
                appendfacet(qh, neighbor)
                set_flag(neighbor, FACET_visible_BIT, True)
                set_ptr(neighbor, FACET_f, 0)
                set_i32(qh, QH_num_visible, i32(qh, QH_num_visible) + 1)
                if flag(neighbor, FACET_good_BIT):
                    goodvisible[] += 1
                if i32(qh, QH_IStracing) >= 4:
                    errprint(qh, cstr("visible"), neighbor, UInt64(0), UInt64(0), UInt64(0))
            else:
                if dist >= -f64(qh, QH_MAXcoplanar):
                    set_flag(neighbor, FACET_coplanarhorizon_BIT, True)
                    zinc_(qh, Zcoplanarhorizon)
                    joggle_restart(qh, "coplanar horizon")
                    coplanar += 1
                    if is_true(qh, QH_MERGING):
                        if dist > 0:
                            if dist > f64(qh, QH_max_outside):
                                set_f64(qh, QH_max_outside, dist)
                            if dist > f64(qh, QH_max_vertex):
                                set_f64(qh, QH_max_vertex, dist)
                            if dist > f64(neighbor, FACET_maxoutside):
                                set_f64(neighbor, FACET_maxoutside, dist)
                        elif dist < f64(qh, QH_min_vertex):
                            set_f64(qh, QH_min_vertex, dist)
                    if tracing(qh, 2):
                        fprintf(qh, 2057, cptr(ferr(qh)), cformat("qh_findhorizon: point p%d is coplanar to horizon f%d, dist=%2.7g < qh->MINvisible(%2.7g)\n"), Int32(pointid(qh, point)), Int32(facet_id(neighbor)), Float64(dist), Float64(f64(qh, QH_MINvisible)))
                else:
                    set_flag(neighbor, FACET_coplanarhorizon_BIT, False)
                zinc_(qh, Ztothorizon)
                numhorizon += 1
                if flag(neighbor, FACET_good_BIT):
                    goodhorizon[] += 1
                if i32(qh, QH_IStracing) >= 4:
                    errprint(qh, cstr("horizon"), neighbor, UInt64(0), UInt64(0), UInt64(0))
        visible = ptr(visible, FACET_next)
    if not numhorizon:
        joggle_restart(qh, "empty horizon")
        fprintf(qh, 6168, cptr(ferr(qh)), cformat("qhull topology error (qh_findhorizon): empty horizon for p%d.  It was above all facets.\n"), Int32(pointid(qh, point)))
        if i32(qh, QH_num_facets) < 100:
            printfacetlist(qh, ptr(qh, QH_facet_list), UInt64(0), ALL)
        errexit(qh, qh_ERRtopology)
    if tracing(qh, 1):
        fprintf(qh, 1041, cptr(ferr(qh)), cformat("qh_findhorizon: %d horizon facets(good %d), %d visible(good %d), %d coplanar\n"), Int32(numhorizon), Int32(goodhorizon[]), Int32(i32(qh, QH_num_visible)), Int32(goodvisible[]), Int32(coplanar))
    if i32(qh, QH_IStracing) >= 4 and i32(qh, QH_num_facets) < 100:
        printlists(qh)


def joggle_restart(qh: UInt64, reason: StaticString) raises QhullFailure:
    joggle_restart(qh, cstr(reason))


def joggle_restart(qh: UInt64, reason: UInt64) raises QhullFailure:
    """Request a joggle restart when enabled; reason is a C string."""
    if joggled(qh):
        if is_true(qh, QH_ALLOWrestart) and not is_true(qh, QH_PREmerge) and not is_true(qh, QH_MERGEexact):
            if tracing(qh, 0):
                fprintf(qh, 26, cptr(ferr(qh)), cformat("qh_joggle_restart: qhull restart because of %s\n"), cptr(reason))
            raise QhullFailure(qh_ERRprec, True, qh + UInt64(QH_restartexit))


def nextfurthest(qh: UInt64, visible: SetOut) raises QhullFailure -> UInt64:
    """qh_nextfurthest: the next furthest point of an outside set from qh.facet_next, and its facet."""
    var loopcount: Int32 = 0
    while True:
        var facet = ptr(qh, QH_facet_next)
        if facet == ptr(qh, QH_facet_tail):
            break
        var overflow = loopcount > i32(qh, QH_num_facets)
        loopcount += 1
        if not facet or overflow:
            fprintf(qh, 6406, cptr(ferr(qh)), cformat("qhull internal error (qh_nextfurthest): null facet or infinite loop detected for qh.facet_next f%d facet_tail f%d\n"), Int32(getid_(facet)), Int32(getid_(ptr(qh, QH_facet_tail))))
            printlists(qh)
            errexit2(qh, qh_ERRqhull, facet, ptr(qh, QH_facet_tail))
        if not ptr(facet, FACET_outsideset):
            set_ptr(qh, QH_facet_next, ptr(facet, FACET_next))
            continue
        var size = return_size(ptr(facet, FACET_outsideset))
        if not size:
            set_free(qh, out_at[UInt64](facet + UInt64(FACET_outsideset)))
            set_ptr(qh, QH_facet_next, ptr(facet, FACET_next))
            continue
        if is_true(qh, QH_NARROWhull):
            if flag(facet, FACET_notfurthest_BIT):
                furthestout(qh, facet)
            _ = set_last(ptr(facet, FACET_outsideset))
            var dist = f64(facet, FACET_furthestdist)
            if dist < f64(qh, QH_MINoutside):
                set_ptr(qh, QH_facet_next, ptr(facet, FACET_next))
                continue
        if not is_true(qh, QH_RANDOMoutside) and not is_true(qh, QH_VIRTUALmemory):
            if is_true(qh, QH_PICKfurthest):
                furthestnext(qh)
                facet = ptr(qh, QH_facet_next)
            visible[] = facet
            return set_dellast(ptr(facet, FACET_outsideset))
        if is_true(qh, QH_RANDOMoutside):
            var outcoplanar: Int32 = 0
            if is_true(qh, QH_NARROWhull):
                var f = ptr(qh, QH_facet_list)
                while f and ptr(f, FACET_next):
                    if f == ptr(qh, QH_facet_next):
                        break
                    if ptr(f, FACET_outsideset):
                        outcoplanar += set_size(qh, ptr(f, FACET_outsideset))
                    f = ptr(f, FACET_next)
            var randr = random_int(qh)
            randr = randr / (RANDOM_MAX + 1)
            randr = floor(Float64(i32(qh, QH_num_outside) - outcoplanar) * randr)
            var idx = Int32(randr)
            var f = ptr(qh, QH_facet_next)
            while f and ptr(f, FACET_next):
                if ptr(f, FACET_outsideset):
                    var fsize = return_size(ptr(f, FACET_outsideset))
                    if not fsize:
                        set_free(qh, out_at[UInt64](f + UInt64(FACET_outsideset)))
                    elif fsize > idx:
                        visible[] = f
                        return set_delnth(qh, ptr(f, FACET_outsideset), idx)
                    else:
                        idx -= fsize
                f = ptr(f, FACET_next)
            fprintf(qh, 6169, cptr(ferr(qh)), cformat("qhull internal error (qh_nextfurthest): num_outside %d is too low\nby at least %d, or a random real %g >= 1.0\n"), Int32(i32(qh, QH_num_outside)), Int32(idx + 1), Float64(randr))
            errexit(qh, qh_ERRqhull)
        else:
            facet = ptr(ptr(qh, QH_facet_tail), FACET_previous)
            var furthest = set_dellast(ptr(facet, FACET_outsideset))
            if not furthest:
                if ptr(facet, FACET_outsideset):
                    set_free(qh, out_at[UInt64](facet + UInt64(FACET_outsideset)))
                removefacet(qh, facet)
                prependfacet(qh, facet, out_at[UInt64](qh + UInt64(QH_facet_list)))
                continue
            visible[] = facet
            return furthest
    return 0


def partitionall(qh: UInt64, vertices: UInt64, points: UInt64, numpoints: Int32) raises QhullFailure:
    """qh_partitionall: partitions all points (except the vertices) into the outside sets of qh.facet_list."""
    var bestdist = -REALmax
    var dist: Float64 = 0
    if tracing(qh, 1):
        fprintf(qh, 1042, cptr(ferr(qh)), cformat("qh_partitionall: partition all points into outside sets\n"))
    var pointset = Array[UInt64, 1](fill=0)
    pointset[0] = set_temp(qh, numpoints)
    set_i32(qh, QH_num_outside, 0)
    var pointp = elem_addr(pointset[0], 0)
    var point = points
    var i = numpoints
    while i:
        i -= 1
        store[UInt64](pointp, point)
        pointp += 8
        point += UInt64(Int(i32(qh, QH_hull_dim)) * 8)
    set_truncate(qh, pointset[0], numpoints)
    var vertexp = first_(vertices)
    while vertexp and load[UInt64](vertexp):
        var vertex = load[UInt64](vertexp)
        vertexp += 8
        var vid = point_id(qh, ptr(vertex, VERTEX_point))
        if vid >= 0:
            store[UInt64](elem_addr(pointset[0], vid), 0)
    var id = point_id(qh, ptr(qh, QH_GOODpointp))
    if id >= 0 and i32(qh, QH_STOPcone) - 1 != id and -i32(qh, QH_STOPpoint) - 1 != id:
        store[UInt64](elem_addr(pointset[0], id), 0)
    if ptr(qh, QH_GOODvertexp) and is_true(qh, QH_ONLYgood) and not is_true(qh, QH_MERGING):
        id = point_id(qh, ptr(qh, QH_GOODvertexp))
        if id >= 0:
            store[UInt64](elem_addr(pointset[0], id), 0)
    if not is_true(qh, QH_BESToutside):
        var distoutside = dist_outside(qh)
        set_zval(qh, Ztotpartition, i32(qh, QH_num_points) - i32(qh, QH_hull_dim) - 1)
        var remaining = i32(qh, QH_num_facets)
        var point_end = numpoints
        var facet = ptr(qh, QH_facet_list)
        while facet and ptr(facet, FACET_next):
            var size = point_end // remaining + 100
            remaining -= 1
            set_ptr(facet, FACET_outsideset, set_new(qh, size))
            var bestpoint: UInt64 = 0
            point_end = 0
            var point_n = set_size(qh, pointset[0])
            for point_i in range(point_n):
                var p = load[UInt64](elem_addr(pointset[0], point_i))
                if p:
                    zinc_(qh, Zpartitionall)
                    dist = distplane_value(qh, p, facet)
                    if dist < distoutside:
                        store[UInt64](elem_addr(pointset[0], point_end), p)
                        point_end += 1
                    else:
                        set_i32(qh, QH_num_outside, i32(qh, QH_num_outside) + 1)
                        if not bestpoint:
                            bestpoint = p
                            bestdist = dist
                        elif dist > bestdist:
                            set_append(qh, out_at[UInt64](facet + UInt64(FACET_outsideset)), bestpoint)
                            bestpoint = p
                            bestdist = dist
                        else:
                            set_append(qh, out_at[UInt64](facet + UInt64(FACET_outsideset)), p)
            if bestpoint:
                set_append(qh, out_at[UInt64](facet + UInt64(FACET_outsideset)), bestpoint)
                set_f64(facet, FACET_furthestdist, bestdist)
            else:
                set_free(qh, out_at[UInt64](facet + UInt64(FACET_outsideset)))
            set_truncate(qh, pointset[0], point_end)
            facet = ptr(facet, FACET_next)
    if (is_true(qh, QH_BESToutside) or is_true(qh, QH_MERGING) or is_true(qh, QH_KEEPcoplanar)
            or is_true(qh, QH_KEEPinside) or is_true(qh, QH_KEEPnearinside)):
        set_u32(qh, QH_findbestnew, 1)
        var point_n = set_size(qh, pointset[0])
        for point_i in range(point_n):
            var p = load[UInt64](elem_addr(pointset[0], point_i))
            if p:
                partitionpoint(qh, p, ptr(qh, QH_facet_list))
        set_u32(qh, QH_findbestnew, 0)
    zadd_(qh, Zpartitionall, zval_(qh, Zpartition))
    set_zval(qh, Zpartition, 0)
    set_tempfree(qh, out_ptr(pointset))
    if i32(qh, QH_IStracing) >= 4:
        printfacetlist(qh, ptr(qh, QH_facet_list), UInt64(0), ALL)


def partitioncoplanar(qh: UInt64, point: UInt64, facet: UInt64, dist: UInt64, allnew: UInt32) raises QhullFailure:
    """qh_partitioncoplanar: partitions coplanar point into a coplanar set (dist is a realT* or NULL)."""
    var bestfacet: UInt64
    var bestdist = Array[Float64, 1](fill=0)
    var nearest: Float64 = 0
    var dist2: Float64 = 0
    var numpart = Array[Int32, 1](fill=0)
    var isoutside = Array[UInt32, 1](fill=0)
    var repartition = False
    if tracing(qh, 4):
        fprintf(qh, 4090, cptr(ferr(qh)), cformat("qh_partitioncoplanar: partition coplanar point p%d starting with f%d dist? %2.2g, allnew? %d, gh.repart_facetid f%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Float64(load[Float64](dist) if dist else 0.0), Int32(allnew), Int32(u32(qh, QH_repart_facetid)))
    set_u32(qh, QH_WAScoplanar, 1)
    if not dist:
        if allnew:
            bestfacet = findbestnew(qh, point, facet, out_ptr(bestdist), ALL, out_ptr(isoutside), out_ptr(numpart))
        else:
            bestfacet = findbest(qh, point, facet, ALL, UInt32(0), u32(qh, QH_DELAUNAY), out_ptr(bestdist),
                                 out_ptr(isoutside), out_ptr(numpart))
        zinc_(qh, Ztotpartcoplanar)
        zadd_(qh, Zpartcoplanar, numpart[0])
        if not is_true(qh, QH_DELAUNAY) and not is_true(qh, QH_KEEPinside):
            if is_true(qh, QH_KEEPnearinside):
                if bestdist[0] < -f64(qh, QH_NEARinside):
                    zinc_(qh, Zcoplanarinside)
                    if tracing(qh, 4):
                        fprintf(qh, 4062, cptr(ferr(qh)), cformat("qh_partitioncoplanar: point p%d is more than near-inside facet f%d dist %2.2g allnew? %d\n"), Int32(pointid(qh, point)), Int32(facet_id(bestfacet)), Float64(bestdist[0]), Int32(allnew))
                    set_u32(qh, QH_repart_facetid, 0)
                    return
            elif bestdist[0] < -f64(qh, QH_MAXcoplanar):
                if tracing(qh, 4):
                    fprintf(qh, 4063, cptr(ferr(qh)), cformat("qh_partitioncoplanar: point p%d is inside facet f%d dist %2.2g allnew? %d\n"), Int32(pointid(qh, point)), Int32(facet_id(bestfacet)), Float64(bestdist[0]), Int32(allnew))
                zinc_(qh, Zcoplanarinside)
                set_u32(qh, QH_repart_facetid, 0)
                return
    else:
        bestfacet = facet
        bestdist[0] = load[Float64](dist)
    if flag(bestfacet, FACET_visible_BIT):
        fprintf(qh, 6405, cptr(ferr(qh)), cformat("qhull internal error (qh_partitioncoplanar): cannot partition coplanar p%d of f%d into visible facet f%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Int32(facet_id(bestfacet)))
        errexit2(qh, qh_ERRqhull, facet, bestfacet)
    if bestdist[0] > f64(qh, QH_max_outside):
        if not dist and facet != bestfacet:
            zinc_(qh, Zpartangle)
            var angle = getangle(qh, ptr(facet, FACET_normal), ptr(bestfacet, FACET_normal))
            if angle < 0:
                nearest = vertex_bestdist(qh, ptr(bestfacet, FACET_vertices))
                zinc_(qh, Zpartcorner)
                if tracing(qh, 2):
                    fprintf(qh, 2058, cptr(ferr(qh)), cformat("qh_partitioncoplanar: repartition coplanar point p%d from f%d as an outside point above corner facet f%d dist %2.2g with angle %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Int32(facet_id(bestfacet)), Float64(bestdist[0]), Float64(angle))
                repartition = True
        if not repartition:
            if bestdist[0] > f64(qh, QH_MAXoutside) * qh_RATIOcoplanaroutside:
                nearest = vertex_bestdist(qh, ptr(bestfacet, FACET_vertices))
                if u32(facet, FACET_id) == u32(bestfacet, FACET_id):
                    if u32(facet, FACET_id) == u32(qh, QH_repart_facetid):
                        fprintf(qh, 6404, cptr(ferr(qh)), cformat("Qhull internal error (qh_partitioncoplanar): infinite loop due to recursive call to qh_partitionpoint.  Repartition point p%d from f%d as a outside point dist %2.2g nearest vertices %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Float64(bestdist[0]), Float64(nearest))
                        errexit(qh, qh_ERRqhull, facet)
                    set_u32(qh, QH_repart_facetid, u32(facet, FACET_id))
                if point == ptr(qh, QH_coplanar_apex):
                    fprintf(qh, 6425, cptr(ferr(qh)), cformat("Qhull topology error (qh_partitioncoplanar): can not repartition coplanar point p%d from f%d as outside point above f%d.  It previously failed to form a cone of facets, dist %2.2g, nearest vertices %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Int32(facet_id(bestfacet)), Float64(bestdist[0]), Float64(nearest))
                    errexit(qh, qh_ERRtopology, facet)
                if nearest < 2 * f64(qh, QH_MAXoutside) * qh_RATIOcoplanaroutside:
                    zinc_(qh, Zparttwisted)
                    fprintf(qh, 7085, cptr(ferr(qh)), cformat("Qhull precision warning: repartition coplanar point p%d from f%d as an outside point above twisted facet f%d dist %2.2g nearest vertices %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Int32(facet_id(bestfacet)), Float64(bestdist[0]), Float64(nearest))
                else:
                    zinc_(qh, Zparthidden)
                    fprintf(qh, 7086, cptr(ferr(qh)), cformat("Qhull precision warning: repartition coplanar point p%d from f%d as an outside point above hidden facet f%d dist %2.2g nearest vertices %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Int32(facet_id(bestfacet)), Float64(bestdist[0]), Float64(nearest))
                repartition = True
        if repartition:
            var oldfindbest = u32(qh, QH_findbestnew)
            set_u32(qh, QH_findbestnew, 0)
            partitionpoint(qh, point, bestfacet)
            set_u32(qh, QH_findbestnew, oldfindbest)
            set_u32(qh, QH_repart_facetid, 0)
            return
        set_u32(qh, QH_repart_facetid, 0)
        set_f64(qh, QH_max_outside, bestdist[0])
        if bestdist[0] > f64(qh, QH_TRACEdist) or i32(qh, QH_IStracing) >= 3:
            fprintf(qh, 3041, cptr(ferr(qh)), cformat("qh_partitioncoplanar: == p%d from f%d increases qh.max_outside to %2.2g of f%d last p%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Float64(bestdist[0]), Int32(facet_id(bestfacet)), Int32(i32(qh, QH_furthest_id)))
            errprint(qh, cstr("DISTANT"), facet, bestfacet, UInt64(0), UInt64(0))
    if u32(qh, QH_KEEPcoplanar) + u32(qh, QH_KEEPinside) + u32(qh, QH_KEEPnearinside) != 0:
        var oldfurthest = set_last(ptr(bestfacet, FACET_coplanarset))
        if oldfurthest:
            zinc_(qh, Zcomputefurthest)
            dist2 = distplane_value(qh, oldfurthest, bestfacet)
        if not oldfurthest or dist2 < bestdist[0]:
            set_append(qh, out_at[UInt64](bestfacet + UInt64(FACET_coplanarset)), point)
        else:
            set_append2ndlast(qh, out_at[UInt64](bestfacet + UInt64(FACET_coplanarset)), point)
    if tracing(qh, 4):
        fprintf(qh, 4064, cptr(ferr(qh)), cformat("qh_partitioncoplanar: point p%d is coplanar with facet f%d (or inside) dist %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(bestfacet)), Float64(bestdist[0]))


def partitionpoint(qh: UInt64, point: UInt64, facet: UInt64) raises QhullFailure:
    """qh_partitionpoint: assigns point to an outside set, a coplanar set, or drops it."""
    var bestdist = Array[Float64, 1](fill=0)
    var isoutside_c = Array[UInt32, 1](fill=0)
    var numpart = Array[Int32, 1](fill=0)
    var isnewoutside = False
    var bestfacet: UInt64
    if is_true(qh, QH_findbestnew):
        bestfacet = findbestnew(qh, point, facet, out_ptr(bestdist), u32(qh, QH_BESToutside), out_ptr(isoutside_c),
                                out_ptr(numpart))
    else:
        bestfacet = findbest(qh, point, facet, u32(qh, QH_BESToutside), ISnewfacets, UInt32(0), out_ptr(bestdist),
                             out_ptr(isoutside_c), out_ptr(numpart))
    var isoutside = isoutside_c[0] != 0
    zinc_(qh, Ztotpartition)
    zadd_(qh, Zpartition, numpart[0])
    if flag(bestfacet, FACET_visible_BIT):
        fprintf(qh, 6293, cptr(ferr(qh)), cformat("qhull internal error (qh_partitionpoint): cannot partition p%d of f%d into visible facet f%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Int32(facet_id(bestfacet)))
        errexit2(qh, qh_ERRqhull, facet, bestfacet)
    if is_true(qh, QH_NARROWhull):
        if is_true(qh, QH_DELAUNAY) and not isoutside and bestdist[0] >= -f64(qh, QH_MAXcoplanar):
            joggle_restart(qh, "nearly incident point (narrow hull)")
        if is_true(qh, QH_KEEPnearinside):
            if bestdist[0] >= -f64(qh, QH_NEARinside):
                isoutside = True
        elif bestdist[0] >= -f64(qh, QH_MAXcoplanar):
            isoutside = True
    if isoutside:
        if not ptr(bestfacet, FACET_outsideset) or not set_last(ptr(bestfacet, FACET_outsideset)):
            set_append(qh, out_at[UInt64](bestfacet + UInt64(FACET_outsideset)), point)
            if not is_true(qh, QH_NARROWhull) or bestdist[0] > f64(qh, QH_MINoutside):
                isnewoutside = True
            set_f64(bestfacet, FACET_furthestdist, bestdist[0])
        else:
            var previousdist = f64(bestfacet, FACET_furthestdist)
            if previousdist < bestdist[0]:
                set_append(qh, out_at[UInt64](bestfacet + UInt64(FACET_outsideset)), point)
                set_f64(bestfacet, FACET_furthestdist, bestdist[0])
                if (is_true(qh, QH_NARROWhull) and previousdist < f64(qh, QH_MINoutside)
                        and bestdist[0] >= f64(qh, QH_MINoutside)):
                    isnewoutside = True
            else:
                set_append2ndlast(qh, out_at[UInt64](bestfacet + UInt64(FACET_outsideset)), point)
        if isnewoutside and ptr(qh, QH_facet_next) != bestfacet:
            if flag(bestfacet, FACET_newfacet_BIT):
                if flag(ptr(qh, QH_facet_next), FACET_newfacet_BIT):
                    set_ptr(qh, QH_facet_next, ptr(qh, QH_newfacet_list))
            else:
                removefacet(qh, bestfacet)
                appendfacet(qh, bestfacet)
                if ptr(qh, QH_newfacet_list):
                    set_flag(bestfacet, FACET_newfacet_BIT, True)
        set_i32(qh, QH_num_outside, i32(qh, QH_num_outside) + 1)
        if tracing(qh, 4):
            fprintf(qh, 4065, cptr(ferr(qh)), cformat("qh_partitionpoint: point p%d is outside facet f%d newfacet? %d, newoutside? %d (or narrowhull)\n"), Int32(pointid(qh, point)), Int32(facet_id(bestfacet)), Int32(Int(flag(bestfacet, FACET_newfacet_BIT))), Int32(Int(isnewoutside)))
    elif is_true(qh, QH_DELAUNAY) or bestdist[0] >= -f64(qh, QH_MAXcoplanar):
        if is_true(qh, QH_DELAUNAY):
            joggle_restart(qh, "nearly incident point")
        zinc_(qh, Zcoplanarpart)
        if (u32(qh, QH_KEEPcoplanar) + u32(qh, QH_KEEPnearinside) != 0) or bestdist[0] > f64(qh, QH_max_outside):
            partitioncoplanar(qh, point, bestfacet, out_addr(out_ptr(bestdist)), u32(qh, QH_findbestnew))
        else:
            if tracing(qh, 4):
                fprintf(qh, 4066, cptr(ferr(qh)), cformat("qh_partitionpoint: point p%d is coplanar to facet f%d (dropped)\n"), Int32(pointid(qh, point)), Int32(facet_id(bestfacet)))
    elif is_true(qh, QH_KEEPnearinside) and bestdist[0] >= -f64(qh, QH_NEARinside):
        zinc_(qh, Zpartnear)
        partitioncoplanar(qh, point, bestfacet, out_addr(out_ptr(bestdist)), u32(qh, QH_findbestnew))
    else:
        zinc_(qh, Zpartinside)
        if tracing(qh, 4):
            fprintf(qh, 4067, cptr(ferr(qh)), cformat("qh_partitionpoint: point p%d is inside all facets, closest to f%d dist %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(bestfacet)), Float64(bestdist[0]))
        if is_true(qh, QH_KEEPinside):
            partitioncoplanar(qh, point, bestfacet, out_addr(out_ptr(bestdist)), u32(qh, QH_findbestnew))


def partitionvisible(qh: UInt64, allpoints: UInt32, numoutside: IntOut) raises QhullFailure:
    """qh_partitionvisible: partitions the outside and coplanar points of qh.visible_list and the deleted
    vertices into the new facets."""
    var coplanar: Int32 = 0
    if tracing(qh, 3):
        fprintf(qh, 3042, cptr(ferr(qh)), cformat("qh_partitionvisible: partition outside and coplanar points of visible and merged facets f%d into new facets f%d\n"), Int32(facet_id(ptr(qh, QH_visible_list))), Int32(facet_id(ptr(qh, QH_newfacet_list))))
    if is_true(qh, QH_ONLYmax):
        if f64(qh, QH_max_vertex) > f64(qh, QH_MINoutside):
            set_f64(qh, QH_MINoutside, f64(qh, QH_max_vertex))
    numoutside[] = 0
    var visible = ptr(qh, QH_visible_list)
    while visible and flag(visible, FACET_visible_BIT):
        if not ptr(visible, FACET_outsideset) and not ptr(visible, FACET_coplanarset):
            visible = ptr(visible, FACET_next)
            continue
        var newfacet = getreplacement(qh, visible)
        if not newfacet:
            newfacet = ptr(qh, QH_newfacet_list)
        if not ptr(newfacet, FACET_next):
            fprintf(qh, 6170, cptr(ferr(qh)), cformat("qhull topology error (qh_partitionvisible): all new facets deleted as\n       degenerate facets. Can not continue.\n"))
            errexit(qh, qh_ERRtopology)
        if ptr(visible, FACET_outsideset):
            var size = set_size(qh, ptr(visible, FACET_outsideset))
            numoutside[] += size
            set_i32(qh, QH_num_outside, i32(qh, QH_num_outside) - size)
            var pointp = first_(ptr(visible, FACET_outsideset))
            while pointp and load[UInt64](pointp):
                var point = load[UInt64](pointp)
                pointp += 8
                partitionpoint(qh, point, newfacet)
        if ptr(visible, FACET_coplanarset) and (u32(qh, QH_KEEPcoplanar) + u32(qh, QH_KEEPinside)
                                                 + u32(qh, QH_KEEPnearinside) != 0):
            var size = set_size(qh, ptr(visible, FACET_coplanarset))
            coplanar += size
            var pointp = first_(ptr(visible, FACET_coplanarset))
            while pointp and load[UInt64](pointp):
                var point = load[UInt64](pointp)
                pointp += 8
                if allpoints:
                    partitionpoint(qh, point, newfacet)
                else:
                    partitioncoplanar(qh, point, newfacet, UInt64(0), u32(qh, QH_findbestnew))
        visible = ptr(visible, FACET_next)
    var delsize = set_size(qh, ptr(qh, QH_del_vertices))
    if delsize > 0:
        if tracing(qh, 3):
            fprintf(qh, 3049, cptr(ferr(qh)), cformat("qh_partitionvisible: partition %d deleted vertices as coplanar? %d points into new facets f%d\n"), Int32(delsize), Int32(Int(not allpoints)), Int32(facet_id(ptr(qh, QH_newfacet_list))))
        var vertexp = first_(ptr(qh, QH_del_vertices))
        while vertexp and load[UInt64](vertexp):
            var vertex = load[UInt64](vertexp)
            vertexp += 8
            if ptr(vertex, VERTEX_point) and not flag(vertex, VERTEX_partitioned_BIT):
                if not ptr(qh, QH_newfacet_list) or ptr(qh, QH_newfacet_list) == ptr(qh, QH_facet_tail):
                    fprintf(qh, 6284, cptr(ferr(qh)), cformat("qhull internal error (qh_partitionvisible): all new facets deleted or none defined.  Can not partition deleted v%d.\n"), Int32(vertex_id(vertex)))
                    errexit(qh, qh_ERRqhull)
                if allpoints:
                    partitionpoint(qh, ptr(vertex, VERTEX_point), ptr(qh, QH_newfacet_list))
                else:
                    partitioncoplanar(qh, ptr(vertex, VERTEX_point), ptr(qh, QH_newfacet_list), UInt64(0), ALL)
                set_flag(vertex, VERTEX_partitioned_BIT, True)
    if tracing(qh, 1):
        fprintf(qh, 1043, cptr(ferr(qh)), cformat("qh_partitionvisible: partitioned %d points from outsidesets, %d points from coplanarsets, and %d deleted vertices\n"), Int32(numoutside[]), Int32(coplanar), Int32(delsize))


def printsummary(qh: UInt64, fp: UInt64) raises QhullFailure:
    """qh_printsummary: prints the summary of the hull and the main statistics to fp."""
    var outerplane = Array[Float64, 1](fill=0)
    var innerplane = Array[Float64, 1](fill=0)
    var numcoplanars: Int32 = 0
    var nonsimplicial: Int32 = 0
    var numdelaunay: Int32 = 0
    var numdel = zval_(qh, Zdelvertextot)
    var numtricoplanars: Int32 = 0
    var size = i32(qh, QH_num_points) + set_size(qh, ptr(qh, QH_other_points))
    var numvertices = i32(qh, QH_num_vertices) - set_size(qh, ptr(qh, QH_del_vertices))
    var id = point_id(qh, ptr(qh, QH_GOODpointp))
    if not checklists(qh, ptr(qh, QH_facet_list)) and not is_true(qh, QH_ERREXITcalled):
        fprintf(qh, 6372, cptr(fp), cformat("qhull internal error: qh_checklists failed at qh_printsummary\n"))
        if i32(qh, QH_num_facets) < 4000:
            printlists(qh)
        errexit(qh, qh_ERRqhull)
    if is_true(qh, QH_DELAUNAY) and is_true(qh, QH_ERREXITcalled):
        var facet = ptr(qh, QH_facet_list)
        while facet and ptr(facet, FACET_next):
            if flag(facet, FACET_visible_BIT):
                set_flag(facet, FACET_good_BIT, False)
            elif flag(facet, FACET_good_BIT):
                if ptr(facet, FACET_normal) and not inthresholds(qh, ptr(facet, FACET_normal), out_at[Float64](0)):
                    set_flag(facet, FACET_good_BIT, False)
                else:
                    numdelaunay += 1
            facet = ptr(facet, FACET_next)
        set_i32(qh, QH_num_good, numdelaunay)
    var facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        if ptr(facet, FACET_coplanarset):
            numcoplanars += set_size(qh, ptr(facet, FACET_coplanarset))
        if flag(facet, FACET_good_BIT):
            if flag(facet, FACET_simplicial_BIT):
                if flag(facet, FACET_keepcentrum_BIT) and flag(facet, FACET_tricoplanar_BIT):
                    numtricoplanars += 1
            elif set_size(qh, ptr(facet, FACET_vertices)) != i32(qh, QH_hull_dim):
                nonsimplicial += 1
        facet = ptr(facet, FACET_next)
    if id >= 0 and i32(qh, QH_STOPcone) - 1 != id and -i32(qh, QH_STOPpoint) - 1 != id:
        size -= 1
    if i32(qh, QH_STOPadd) != 0 or i32(qh, QH_STOPcone) != 0 or i32(qh, QH_STOPpoint) != 0:
        fprintf(qh, 9288, cptr(fp), cformat("\nEarly exit due to 'TAn', 'TVn', 'TCn', 'TRn', or precision error with 'QJn'."))
    var goodused = False
    if is_true(qh, QH_ERREXITcalled):
        pass
    elif is_true(qh, QH_UPPERdelaunay):
        if is_true(qh, QH_GOODvertex) or is_true(qh, QH_GOODpoint) or is_true(qh, QH_SPLITthresholds):
            goodused = True
    elif is_true(qh, QH_DELAUNAY):
        if is_true(qh, QH_GOODvertex) or is_true(qh, QH_GOODpoint) or is_true(qh, QH_GOODthreshold):
            goodused = True
    elif i32(qh, QH_num_good) > 0 or is_true(qh, QH_GOODthreshold):
        goodused = True
    var nummerged = zval_(qh, Ztotmerge) - zval_(qh, Zcyclehorizon) + zval_(qh, Zcyclefacettot)
    var good = Int64(cstr(" 'good'")) if goodused else Int64(cstr(""))
    var hull_dim = Int64(i32(qh, QH_hull_dim))
    if is_true(qh, QH_VORONOI):
        if is_true(qh, QH_UPPERdelaunay):
            fprintf(qh, 9289, cptr(fp), cformat("\nFurthest-site Voronoi vertices by the convex hull of %d points in %d-d:\n\n"), Int32(size), Int32(hull_dim))
        else:
            fprintf(qh, 9290, cptr(fp), cformat("\nVoronoi diagram by the convex hull of %d points in %d-d:\n\n"), Int32(size), Int32(hull_dim))
        fprintf(qh, 9291, cptr(fp), cformat("  Number of Voronoi regions%s: %d\n"), cptr(Int64(cstr(" and at-infinity")) if is_true(qh, QH_ATinfinity) else Int64(cstr(""))), Int32(numvertices))
        if numdel:
            fprintf(qh, 9292, cptr(fp), cformat("  Total number of deleted points due to merging: %d\n"), Int32(numdel))
        if numcoplanars - numdel > 0:
            fprintf(qh, 9293, cptr(fp), cformat("  Number of nearly incident points: %d\n"), Int32(numcoplanars - numdel))
        elif size - numvertices - numdel > 0:
            fprintf(qh, 9294, cptr(fp), cformat("  Total number of nearly incident points: %d\n"), Int32(size - numvertices - numdel))
        fprintf(qh, 9295, cptr(fp), cformat("  Number of%s Voronoi vertices: %d\n"), cptr(good), Int32(i32(qh, QH_num_good)))
        if nonsimplicial:
            fprintf(qh, 9296, cptr(fp), cformat("  Number of%s non-simplicial Voronoi vertices: %d\n"), cptr(good), Int32(nonsimplicial))
    elif is_true(qh, QH_DELAUNAY):
        if is_true(qh, QH_UPPERdelaunay):
            fprintf(qh, 9297, cptr(fp), cformat("\nFurthest-site Delaunay triangulation by the convex hull of %d points in %d-d:\n\n"), Int32(size), Int32(hull_dim))
        else:
            fprintf(qh, 9298, cptr(fp), cformat("\nDelaunay triangulation by the convex hull of %d points in %d-d:\n\n"), Int32(size), Int32(hull_dim))
        fprintf(qh, 9299, cptr(fp), cformat("  Number of input sites%s: %d\n"), cptr(Int64(cstr(" and at-infinity")) if is_true(qh, QH_ATinfinity) else Int64(cstr(""))), Int32(numvertices))
        if numdel:
            fprintf(qh, 9300, cptr(fp), cformat("  Total number of deleted points due to merging: %d\n"), Int32(numdel))
        if numcoplanars - numdel > 0:
            fprintf(qh, 9301, cptr(fp), cformat("  Number of nearly incident points: %d\n"), Int32(numcoplanars - numdel))
        elif size - numvertices - numdel > 0:
            fprintf(qh, 9302, cptr(fp), cformat("  Total number of nearly incident points: %d\n"), Int32(size - numvertices - numdel))
        fprintf(qh, 9303, cptr(fp), cformat("  Number of%s Delaunay regions: %d\n"), cptr(good), Int32(i32(qh, QH_num_good)))
        if nonsimplicial:
            fprintf(qh, 9304, cptr(fp), cformat("  Number of%s non-simplicial Delaunay regions: %d\n"), cptr(good), Int32(nonsimplicial))
    elif is_true(qh, QH_HALFspace):
        fprintf(qh, 9305, cptr(fp), cformat("\nHalfspace intersection by the convex hull of %d points in %d-d:\n\n"), Int32(size), Int32(hull_dim))
        fprintf(qh, 9306, cptr(fp), cformat("  Number of halfspaces: %d\n"), Int32(size))
        fprintf(qh, 9307, cptr(fp), cformat("  Number of non-redundant halfspaces: %d\n"), Int32(numvertices))
        if numcoplanars:
            var s: UInt64
            if is_true(qh, QH_KEEPinside) and is_true(qh, QH_KEEPcoplanar):
                s = cstr("similar and redundant")
            elif is_true(qh, QH_KEEPinside):
                s = cstr("redundant")
            else:
                s = cstr("similar")
            fprintf(qh, 9308, cptr(fp), cformat("  Number of %s halfspaces: %d\n"), cptr(s), Int32(numcoplanars))
        fprintf(qh, 9309, cptr(fp), cformat("  Number of intersection points: %d\n"), Int32(i32(qh, QH_num_facets) - i32(qh, QH_num_visible)))
        if goodused:
            fprintf(qh, 9310, cptr(fp), cformat("  Number of 'good' intersection points: %d\n"), Int32(i32(qh, QH_num_good)))
        if nonsimplicial:
            fprintf(qh, 9311, cptr(fp), cformat("  Number of%s non-simplicial intersection points: %d\n"), cptr(good), Int32(nonsimplicial))
    else:
        fprintf(qh, 9312, cptr(fp), cformat("\nConvex hull of %d points in %d-d:\n\n"), Int32(size), Int32(hull_dim))
        fprintf(qh, 9313, cptr(fp), cformat("  Number of vertices: %d\n"), Int32(numvertices))
        if numcoplanars:
            var s: UInt64
            if is_true(qh, QH_KEEPinside) and is_true(qh, QH_KEEPcoplanar):
                s = cstr("coplanar and interior")
            elif is_true(qh, QH_KEEPinside):
                s = cstr("interior")
            else:
                s = cstr("coplanar")
            fprintf(qh, 9314, cptr(fp), cformat("  Number of %s points: %d\n"), cptr(s), Int32(numcoplanars))
        fprintf(qh, 9315, cptr(fp), cformat("  Number of facets: %d\n"), Int32(i32(qh, QH_num_facets) - i32(qh, QH_num_visible)))
        if goodused:
            fprintf(qh, 9316, cptr(fp), cformat("  Number of 'good' facets: %d\n"), Int32(i32(qh, QH_num_good)))
        if nonsimplicial:
            fprintf(qh, 9317, cptr(fp), cformat("  Number of%s non-simplicial facets: %d\n"), cptr(good), Int32(nonsimplicial))
    if numtricoplanars:
        fprintf(qh, 9318, cptr(fp), cformat("  Number of triangulated facets: %d\n"), Int32(numtricoplanars))
    fprintf(qh, 9319, cptr(fp), cformat("\nStatistics for: %s | %s"), cptr(addr(qh, QH_rbox_command)), cptr(addr(qh, QH_qhull_command)))
    if i32(qh, QH_ROTATErandom) != INT_MIN:
        fprintf(qh, 9320, cptr(fp), cformat(" QR%d\n\n"), Int32(i32(qh, QH_ROTATErandom)))
    else:
        fprintf(qh, 9321, cptr(fp), cformat("\n\n"))
    fprintf(qh, 9322, cptr(fp), cformat("  Number of points processed: %d\n"), Int32(zval_(qh, Zprocessed)))
    fprintf(qh, 9323, cptr(fp), cformat("  Number of hyperplanes created: %d\n"), Int32(zval_(qh, Zsetplane)))
    if is_true(qh, QH_DELAUNAY):
        fprintf(qh, 9324, cptr(fp), cformat("  Number of facets in hull: %d\n"), Int32(i32(qh, QH_num_facets) - i32(qh, QH_num_visible)))
    fprintf(qh, 9325, cptr(fp), cformat("  Number of distance tests for qhull: %d\n"), Int32(zval_(qh, Zpartition) + zval_(qh, Zpartitionall) + zval_(qh, Znumvisibility)
                  + zval_(qh, Zpartcoplanar)))
    if nummerged:
        fprintf(qh, 9330, cptr(fp), cformat("  Number of distance tests for merging: %d\n"), Int32(zval_(qh, Zbestdist) + zval_(qh, Zcentrumtests) + zval_(qh, Zvertextests)
                      + zval_(qh, Zdistcheck) + zval_(qh, Zdistzero)))
        fprintf(qh, 9331, cptr(fp), cformat("  Number of distance tests for checking: %d\n"), Int32(zval_(qh, Zcheckpart) + zval_(qh, Zdistconvex)))
        fprintf(qh, 9332, cptr(fp), cformat("  Number of merged facets: %d\n"), Int32(nummerged))
    var numpinched = zval_(qh, Zpinchduplicate) + zval_(qh, Zpinchedvertex)
    if numpinched:
        fprintf(qh, 9375, cptr(fp), cformat("  Number of merged pinched vertices: %d\n"), Int32(numpinched))
    if not is_true(qh, QH_RANDOMoutside) and is_true(qh, QH_QHULLfinished):
        var cpu = Float64(ptr(qh, QH_hulltime))
        cpu /= SECticks
        set_wval(qh, Wcpu, cpu)
        fprintf(qh, 9333, cptr(fp), cformat("  CPU seconds to compute hull (after input): %2.4g\n"), Float64(cpu))
    if i32(qh, QH_RERUN) != 0:
        if not is_true(qh, QH_PREmerge) and not is_true(qh, QH_MERGEexact):
            fprintf(qh, 9334, cptr(fp), cformat("  Percentage of runs with precision errors: %4.1f\n"), Float64(Float64(zval_(qh, Zretry)) * 100.0 / Float64(i32(qh, QH_build_cnt))))
    elif joggled(qh):
        if zval_(qh, Zretry):
            fprintf(qh, 9335, cptr(fp), cformat("  After %d retries, input joggled by: %2.2g\n"), Int32(zval_(qh, Zretry)), Float64(f64(qh, QH_JOGGLEmax)))
        else:
            fprintf(qh, 9336, cptr(fp), cformat("  Input joggled by: %2.2g\n"), Float64(f64(qh, QH_JOGGLEmax)))
    if f64(qh, QH_totarea) != 0.0:
        fprintf(qh, 9337, cptr(fp), cformat("  %s facet area:   %2.8g\n"), cptr(Int64(cstr("Approximate")) if zval_(qh, Ztotmerge) else Int64(cstr("Total"))), Float64(f64(qh, QH_totarea)))
    if f64(qh, QH_totvol) != 0.0:
        fprintf(qh, 9338, cptr(fp), cformat("  %s volume:       %2.8g\n"), cptr(Int64(cstr("Approximate")) if zval_(qh, Ztotmerge) else Int64(cstr("Total"))), Float64(f64(qh, QH_totvol)))
    if is_true(qh, QH_MERGING):
        outerinner(qh, UInt64(0), out_ptr(outerplane), out_ptr(innerplane))
        if outerplane[0] > 2 * f64(qh, QH_DISTround):
            fprintf(qh, 9339, cptr(fp), cformat("  Maximum distance of point above facet: %2.2g"), Float64(outerplane[0]))
            var ratio = outerplane[0] / (f64(qh, QH_ONEmerge) + f64(qh, QH_DISTround))
            if (ratio > 0.05 and 2 * f64(qh, QH_ONEmerge) > f64(qh, QH_MINoutside)
                    and f64(qh, QH_JOGGLEmax) > REALmax / 2):
                fprintf(qh, 9340, cptr(fp), cformat(" (%.1fx)\n"), Float64(ratio))
            else:
                fprintf(qh, 9341, cptr(fp), cformat("\n"))
        if innerplane[0] < -2 * f64(qh, QH_DISTround):
            fprintf(qh, 9342, cptr(fp), cformat("  Maximum distance of vertex below facet: %2.2g"), Float64(innerplane[0]))
            var ratio = -innerplane[0] / (f64(qh, QH_ONEmerge) + f64(qh, QH_DISTround))
            if ratio > 0.05 and f64(qh, QH_JOGGLEmax) > REALmax / 2:
                fprintf(qh, 9343, cptr(fp), cformat(" (%.1fx)\n"), Float64(ratio))
            else:
                fprintf(qh, 9344, cptr(fp), cformat("\n"))
    fprintf(qh, 9345, cptr(fp), cformat("\n"))

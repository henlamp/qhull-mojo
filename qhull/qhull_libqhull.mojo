# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Quickhull construction, horizon and partition steps from libqhull_r.c."""
from qhull_errors import QhullFailure
from cstdio import cptr, cformat
from std.ffi import external_call
from std.math import floor
from qhull import cstr, errexit, fprintf, maybe
from qhull_layout import *
from qhull_geom import (
    dist_outside, distplane_value, facet_id, ferr, findbest, findbestnew, getangle, getid_, pointid, point_id,
    qh_IDnone,
)
from qhull_global import freebuild, option
from qhull_geom2 import detmaxoutside, inthresholds, joggleinput, outerinner, vertex_bestdist
from qhull_merge import (
    all_vertexmerges, checkzero, freemergesets, getpinchedmerges, initmergesets, postmerge, premerge,
    DIMreduceBuild,
)
from qhull_poly import (
    ALL, NOT_ALL, appendfacet, delfacet, deletevisible, delvertex, getreplacement, makenewplanes,
    matchnewfacets, removefacet, attachnewfacets, tracing, update_vertexneighbors_cone, vertex_id,
)
from qhull_poly2 import (
    ALGORITHMfault, check_maxout, checkconvex, checklists, checkpolygon, findgood, furthestnext, furthestout,
    initbuild, makenewfacets, nearcoplanar, outcoplanar, prependfacet, printlists, qh_RESETvisible, resetlists,
)
from qhull_random import RANDOM_MAX, random_int
from qhull_set import (
    set_append, set_append2ndlast, set_dellast, set_delnth, set_free, set_last, set_new, set_size, set_temp,
    set_tempfree, set_truncate,
)
from qhull_stat import INT_MAX, INT_MIN, wval_, zval_, wadd_, wmax_, zadd_, zinc_, zmax_, zval_
from qhull_user import errprint, printfacetlist
from refs import CBool, Ref, Set
from structs import Facet, QhT, Vertex

# libqhull_r.h / user_r.h constants
comptime RATIOtrypinched: Float64 = 4.0  # qh_RATIOtrypinched
comptime JOGGLEmaxretry: Int32 = 50  # qh_JOGGLEmaxretry
comptime SECticks: Float64 = 1000000.0  # qh_SECticks (CLOCKS_PER_SEC)
comptime ISnewfacets = True  # qh_ISnewfacets


@inline(.always)
def cpu_clock() -> UInt64:
    return UInt64(external_call["clock", Int64]())


@inline(.always)
def joggled(qh: Ref[QhT]) -> Bool:
    return qh[].JOGGLEmax < REALmax / 2


@inline(.always)
def half_int(value: UInt32) -> Int32:
    """(int)value/2: the bits as int, divided toward zero."""
    var v = value.cast[DType.int32]()
    return -((-v) // 2) if v < 0 else v // 2


def qhull(qh: Ref[QhT]) raises QhullFailure:
    """qh_qhull: computes the convex hull of qh.first_point (after qh_init_B)."""
    var numoutside = Int32(0)
    qh[].hulltime = cpu_clock()
    if qh[].RERUN != 0 or joggled(qh):
        build_withrestart(qh)
    else:
        initbuild(qh)
        buildhull(qh)
    if not qh[].STOPadd and not qh[].STOPcone and not qh[].STOPpoint:
        if qh[].ZEROall_ok and not qh[].TESTvneighbors and qh[].MERGEexact:
            _ = checkzero(qh, ALL)
        if qh[].ZEROall_ok and not qh[].TESTvneighbors and not qh[].WAScoplanar:
            if tracing(qh, 2):
                fprintf(qh, 2055, ferr(qh).address, cformat("qh_qhull: all facets are clearly convex and no coplanar points.  Post-merging and check of maxout not needed.\n"))
            qh[].DOcheckmax = False
        else:
            initmergesets(qh)
            if qh[].MERGEexact or (qh[].hull_dim > DIMreduceBuild and qh[].PREmerge):
                postmerge(qh, cstr("First post-merge"), qh[].premerge_centrum, qh[].premerge_cos,
                          False if qh[].POSTmerge else Bool(qh[].TESTvneighbors))
            elif not qh[].POSTmerge and qh[].TESTvneighbors:
                postmerge(qh, cstr("For testing vertex neighbors"), qh[].premerge_centrum,
                          qh[].premerge_cos, True)
            if qh[].POSTmerge:
                postmerge(qh, cstr("For post-merging"), qh[].postmerge_centrum, qh[].postmerge_cos,
                          Bool(qh[].TESTvneighbors))
            if qh[].visible_list == qh[].facet_list:
                qh[].findbestnew = True
                partitionvisible(qh, NOT_ALL, numoutside)
                qh[].findbestnew = False
                deletevisible(qh)
                resetlists(qh, False, qh_RESETvisible)
            all_vertexmerges(qh, -1, None, None)
            freemergesets(qh)
        if qh[].TRACEpoint == qh_IDunknown and qh[].TRACElevel > qh[].IStracing:
            qh[].IStracing = qh[].TRACElevel
            fprintf(qh, 2112, ferr(qh).address, cformat("qh_qhull: finished qh_buildhull and qh_postmerge, start tracing (TP-1)\n"))
        if qh[].DOcheckmax:
            if qh[].REPORTfreq != 0:
                buildtracing(qh, None, None)
                fprintf(qh, 8115, ferr(qh).address, cformat("\nTesting all coplanar points.\n"))
            check_maxout(qh)
        if qh[].KEEPnearinside and not qh[].maxoutdone:
            nearcoplanar(qh)
    if set_size(qh, qh[].qhmem.tempstack) != 0:
        fprintf(qh, 6164, ferr(qh).address, cformat("qhull internal error (qh_qhull): temporary sets not empty(%d) at end of Qhull\n"), Int32(set_size(qh, qh[].qhmem.tempstack)))
        errexit(qh, qh_ERRqhull)
    qh[].hulltime = cpu_clock() - qh[].hulltime
    qh[].QHULLfinished = True
    if tracing(qh, 1):
        fprintf(qh, 1036, ferr(qh).address, cformat("Qhull: algorithm completed\n"))


def addpoint(qh: Ref[QhT], furthest: Ref[Float64], facet_in: Ref[Facet], checkdist: Bool) raises QhullFailure -> Bool:
    """qh_addpoint: adds point furthest (above facet) to the hull; False if the user requested an early
    termination."""
    var facet = facet_in
    var dist = Float64(0)
    var pbalance: Float64
    var replacefacet = Ref[Facet]()
    var isoutside = CBool(False)
    var numpart = Int32(0)
    var numpoints = Int32(0)
    var goodvisible = Int32(0)
    var goodhorizon = Int32(0)
    var apexpointid: Int32
    qh[].maxoutdone = False
    if point_id(qh, furthest) == qh_IDunknown:
        set_append(qh, qh[].other_points, furthest)
    if not facet:
        fprintf(qh, 6213, ferr(qh).address, cformat("qhull internal error (qh_addpoint): NULL facet.  Need to call qh_findbestfacet first\n"))
        errexit(qh, qh_ERRqhull)
    detmaxoutside(qh)
    if checkdist:
        facet = findbest(qh, furthest, facet, NOT_ALL, False, False, dist, maybe(isoutside),
                         numpart)
        zadd_(qh, Zpartition, numpart)
        if not isoutside:
            zinc_(qh, Znotmax)
            facet[].put(Facet.NOTFURTHEST, True)
            partitioncoplanar(qh, furthest, facet, dist, Bool(qh[].findbestnew))
            return True
    buildtracing(qh, furthest, facet)
    if qh[].STOPpoint < 0 and qh[].furthest_id == -qh[].STOPpoint - 1:
        facet[].put(Facet.NOTFURTHEST, True)
        return False
    findhorizon(qh, furthest, facet, goodvisible, goodhorizon)
    if qh[].ONLYgood and not qh[].GOODclosest and not (goodvisible + goodhorizon):
        zinc_(qh, Znotgood)
        facet[].put(Facet.NOTFURTHEST, True)
        resetlists(qh, False, qh_RESETvisible)
        return True
    var apex = buildcone(qh, furthest, facet, goodhorizon, replacefacet)
    if not apex:
        if qh[].ONLYgood:
            return True
        if replacefacet:
            var retry = qh[].retry_addpoint
            qh[].retry_addpoint = retry + 1
            if retry >= qh[].num_vertices:
                fprintf(qh, 6296, ferr(qh).address, cformat("qhull internal error (qh_addpoint): infinite loop (%d retries) of merging pinched vertices due to dupridge for point p%d, facet f%d, and %d vertices\n"), Int32(qh[].retry_addpoint), Int32(pointid(qh, furthest)), Int32(facet_id(facet)), Int32(qh[].num_vertices))
                errexit(qh, qh_ERRqhull, facet)
            return addpoint(qh, furthest, replacefacet, True)
        qh[].retry_addpoint = 0
        return True
    if qh[].retry_addpoint != 0:
        zinc_(qh, Zretryadd)
        zadd_(qh, Zretryaddtot, qh[].retry_addpoint)
        zmax_(qh, Zretryaddmax, qh[].retry_addpoint)
        qh[].retry_addpoint = 0
    apexpointid = point_id(qh, apex[].point)
    zinc_(qh, Zprocessed)
    if qh[].STOPcone != 0 and qh[].furthest_id == qh[].STOPcone - 1:
        facet[].put(Facet.NOTFURTHEST, True)
        return False
    qh[].findbestnew = False
    if qh[].PREmerge or qh[].MERGEexact:
        initmergesets(qh)
        premerge(qh, apexpointid, qh[].premerge_centrum, qh[].premerge_cos)
        if zval_(qh, Ztotmerge) > 50:
            qh[].findbestnew = True
        else:
            var newfacet = qh[].newfacet_list
            while newfacet and newfacet[].next:
                if not newfacet[].has(Facet.SIMPLICIAL):
                    qh[].findbestnew = True
                    break
                newfacet = newfacet[].next
    elif qh[].BESToutside:
        qh[].findbestnew = True
    if qh[].IStracing >= 4:
        checkpolygon(qh, qh[].visible_list)
    partitionvisible(qh, NOT_ALL, numpoints)
    qh[].findbestnew = False
    qh[].findbest_notsharp = False
    zinc_(qh, Zpbalance)
    pbalance = Float64(numpoints) - Float64(qh[].hull_dim) \
        * Float64(qh[].num_points - qh[].num_vertices) / Float64(qh[].num_vertices)
    wadd_(qh, Wpbalance, pbalance)
    wadd_(qh, Wpbalance2, pbalance * pbalance)
    deletevisible(qh)
    zmax_(qh, Zmaxvertex, qh[].num_vertices)
    qh[].NEWfacets = False
    if qh[].IStracing >= 4:
        if qh[].num_facets < 200:
            printlists(qh)
        printfacetlist(qh, qh[].newfacet_list, None, ALL)
        checkpolygon(qh, qh[].facet_list)
    elif qh[].CHECKfrequently:
        if qh[].num_facets < 1000:
            checkpolygon(qh, qh[].facet_list)
        else:
            checkpolygon(qh, qh[].newfacet_list)
    if (qh[].STOPpoint > 0 and qh[].furthest_id == qh[].STOPpoint - 1
            and set_size(qh, qh[].vertex_mergeset) > 0):
        return False
    resetlists(qh, True, qh_RESETvisible)
    if qh[].facet_mergeset:
        all_vertexmerges(qh, apexpointid, None, None)
        freemergesets(qh)
    if qh[].STOPpoint > 0 and qh[].furthest_id == qh[].STOPpoint - 1:
        return False
    if tracing(qh, 2):
        fprintf(qh, 2056, ferr(qh).address, cformat("qh_addpoint: added p%d to convex hull with point balance %2.2g\n"), Int32(pointid(qh, furthest)), Float64(pbalance))
    return True


def build_withrestart(qh: Ref[QhT]) raises QhullFailure:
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


def build_withrestart_begin(qh: Ref[QhT]):
    qh[].ALLOWrestart = True


def build_withrestart_step(qh: Ref[QhT], restart: Int32) raises QhullFailure -> Bool:
    """Run one build attempt, restoring restart state when needed."""
    if restart:
        qh[].last_errcode = qh_ERRnone
        zinc_(qh, Zretry)
        wmax_(qh, Wretrymax, qh[].JOGGLEmax)
        qh[].STOPcone = qh_IDunknown
        for vertex in qh[].del_vertices:
            if vertex[].point and not vertex[].has(Vertex.PARTITIONED):
                vertex[].put(Vertex.PARTITIONED, True)
    if qh[].RERUN == 0 and joggled(qh):
        if qh[].build_cnt > JOGGLEmaxretry:
            fprintf(qh, 6229, ferr(qh).address, cformat("qhull input error: %d attempts to construct a convex hull with joggled input.  Increase joggle above 'QJ%2.2g' or modify qh_JOGGLE... parameters in user_r.h\n"), Int32(qh[].build_cnt), Float64(qh[].JOGGLEmax))
            errexit(qh, qh_ERRinput)
        if qh[].build_cnt != 0 and not restart:
            return False
    elif qh[].build_cnt != 0 and qh[].build_cnt >= qh[].RERUN:
        return False
    qh[].STOPcone = 0
    freebuild(qh, True)
    qh[].build_cnt = qh[].build_cnt + 1
    if qh[].qhull_optionsiz == 0:
        qh[].qhull_optionsiz = Int32(external_call["strlen", UInt64](Ref(to=qh[].qhull_options[0])))
    else:
        qh[].qhull_options[Int(qh[].qhull_optionsiz)] = 0
        qh[].qhull_optionlen = qh_OPTIONline
    option(qh, "_run", i=qh[].build_cnt)
    if qh[].build_cnt == qh[].RERUN:
        qh[].IStracing = qh[].TRACElastrun
        if (qh[].TRACEpoint != qh_IDnone or qh[].TRACEdist < REALmax / 2
                or qh[].TRACEmerge):
            qh[].TRACElevel = qh[].IStracing if qh[].IStracing != 0 else 3
            qh[].IStracing = 0
        qh[].qhmem.IStracing = qh[].IStracing
    if joggled(qh):
        joggleinput(qh)
    initbuild(qh)
    buildhull(qh)
    if joggled(qh) and not qh[].MERGING:
        checkconvex(qh, qh[].facet_list, ALGORITHMfault)
    return True


def build_withrestart_end(qh: Ref[QhT]):
    qh[].ALLOWrestart = False


def buildcone(qh: Ref[QhT], furthest: Ref[Float64], facet: Ref[Facet], goodhorizon: Int32, mut retryfacet: Ref[Facet]) raises QhullFailure -> Ref[Vertex]:
    """qh_buildcone: builds the cone of new facets from furthest to the horizon; returns the apex, or NULL
    (with *retryfacet if merging pinched vertices will resolve a dupridge)."""
    retryfacet = None
    qh[].first_newfacet = qh[].facet_id
    qh[].NEWtentative = qh[].MERGEpinched or qh[].ONLYgood
    var apex = makenewfacets(qh, furthest)
    var numnew = Int32(qh[].facet_id - qh[].first_newfacet)
    var newbalance = Float64(numnew) - Float64(qh[].num_facets - qh[].num_visible) \
        * Float64(qh[].hull_dim) / Float64(qh[].num_vertices)
    if qh[].ONLYgood:
        if not buildcone_onlygood(qh, apex, goodhorizon):
            facet[].put(Facet.NOTFURTHEST, True)
            return None
    elif qh[].MERGEpinched:
        if buildcone_mergepinched(qh, apex, facet, retryfacet):
            return None
    else:
        _ = matchnewfacets(qh)
        makenewplanes(qh)
        update_vertexneighbors_cone(qh)
    wadd_(qh, Wnewbalance, newbalance)
    wadd_(qh, Wnewbalance2, newbalance * newbalance)
    if tracing(qh, 2):
        fprintf(qh, 2067, ferr(qh).address, cformat("qh_buildcone: created %d newfacets for p%d(v%d) new facet balance %2.2g\n"), Int32(numnew), Int32(pointid(qh, furthest)), Int32(vertex_id(apex)), Float64(newbalance))
    return apex


def buildcone_mergepinched(qh: Ref[QhT], apex: Ref[Vertex], facet: Ref[Facet], mut retryfacet: Ref[Facet]) raises QhullFailure -> Bool:
    """qh_buildcone_mergepinched: merges pinched vertices of wide dupridges instead of building the cone;
    True if the new facets were deleted."""
    var iscoplanar = CBool(False)
    retryfacet = None
    var maxdupdist = matchnewfacets(qh)
    if maxdupdist > RATIOtrypinched * qh[].ONEmerge:
        if qh[].IStracing >= 4 and qh[].num_facets < 1000:
            printlists(qh)
        initmergesets(qh)
        if getpinchedmerges(qh, apex, maxdupdist, iscoplanar):
            var newfacet = qh[].newfacet_list
            while newfacet and newfacet[].next:
                var nextfacet = newfacet[].next
                delfacet(qh, newfacet)
                newfacet = nextfacet
            var apexpoint = apex[].point
            var apexpointid = point_id(qh, apexpoint)
            delvertex(qh, apex)
            resetlists(qh, False, qh_RESETvisible)
            if iscoplanar:
                zinc_(qh, Zpinchedapex)
                facet[].put(Facet.NOTFURTHEST, True)
                partitioncoplanar(qh, apexpoint, facet, None, Bool(qh[].findbestnew))
            else:
                all_vertexmerges(qh, apexpointid, facet, maybe(retryfacet))
            freemergesets(qh)
            return True
        freemergesets(qh)
    attachnewfacets(qh)
    makenewplanes(qh)
    update_vertexneighbors_cone(qh)
    return False


def buildcone_onlygood(qh: Ref[QhT], apex: Ref[Vertex], goodhorizon: Int32) raises QhullFailure -> Bool:
    """qh_buildcone_onlygood: for qh.ONLYgood, keeps the cone only if a new facet is good."""
    makenewplanes(qh)
    if findgood(qh, qh[].newfacet_list, goodhorizon) == 0:
        if not qh[].GOODclosest:
            var newfacet = qh[].newfacet_list
            while newfacet and newfacet[].next:
                var nextfacet = newfacet[].next
                delfacet(qh, newfacet)
                newfacet = nextfacet
            delvertex(qh, apex)
            resetlists(qh, False, qh_RESETvisible)
            zinc_(qh, Znotgoodnew)
            return False
    attachnewfacets(qh)
    _ = matchnewfacets(qh)
    update_vertexneighbors_cone(qh)
    return True


def buildhull(qh: Ref[QhT]) raises QhullFailure:
    """qh_buildhull: adds the furthest outside points one by one to the initial hull."""
    var facet = Ref[Facet]()
    var furthest: Ref[Float64]
    if tracing(qh, 1):
        fprintf(qh, 1037, ferr(qh).address, cformat("qh_buildhull: start build hull\n"))
    var f = qh[].facet_list
    while f and f[].next:
        if f[].has(Facet.VISIBLE) or f[].has(Facet.NEWFACET):
            fprintf(qh, 6165, ferr(qh).address, cformat("qhull internal error (qh_buildhull): visible or new facet f%d in facet list\n"), Int32(facet_id(f)))
            errexit(qh, qh_ERRqhull, f)
        f = f[].next
    var vertex = qh[].vertex_list
    while vertex and vertex[].next:
        if vertex[].has(Vertex.NEWFACET):
            fprintf(qh, 6166, ferr(qh).address, cformat("qhull internal error (qh_buildhull): new vertex f%d in vertex list\n"), Int32(vertex_id(vertex)))
            errprint(qh, cstr("ERRONEOUS"), None, None, None, vertex)
            errexit(qh, qh_ERRqhull)
        var id = point_id(qh, vertex[].point)
        if ((qh[].STOPpoint > 0 and id == qh[].STOPpoint - 1)
                or (qh[].STOPpoint < 0 and id == -qh[].STOPpoint - 1)
                or (qh[].STOPcone > 0 and id == qh[].STOPcone - 1)):
            if tracing(qh, 1):
                fprintf(qh, 1038, ferr(qh).address, cformat("qh_buildhull: stop point or cone P%d in initial hull\n"), Int32(id))
            return
        vertex = vertex[].next
    qh[].facet_next = qh[].facet_list
    while True:
        furthest = nextfurthest(qh, facet)
        if not furthest:
            break
        qh[].num_outside = qh[].num_outside - 1
        if (qh[].STOPadd > 0
                and qh[].num_vertices - qh[].hull_dim - 1 >= qh[].STOPadd - 1):
            if tracing(qh, 1):
                fprintf(qh, 1059, ferr(qh).address, cformat("qh_buildhull: stop after adding %d vertices\n"), Int32(qh[].STOPadd - 1))
            return
        if not addpoint(qh, furthest, facet, Bool(qh[].ONLYmax)):
            break
    if qh[].NARROWhull:
        outcoplanar(qh)
    if qh[].num_outside != 0 and not furthest:
        fprintf(qh, 6167, ferr(qh).address, cformat("qhull internal error (qh_buildhull): %d outside points were never processed.\n"), Int32(qh[].num_outside))
        errexit(qh, qh_ERRqhull)
    if tracing(qh, 1):
        fprintf(qh, 1039, ferr(qh).address, cformat("qh_buildhull: completed the hull construction\n"))


def local_tm() -> Ref[Int32]:
    """localtime(time()): the struct tm, which begins with seconds, minutes and hours."""
    var timedata = Int64(0)
    _ = external_call["time", Int64](Pointer(to=timedata))
    return external_call["localtime", Ref[Int32]](Pointer(to=timedata))


def buildtracing(qh: Ref[QhT], furthest: Ref[Float64], facet: Ref[Facet]) raises QhullFailure:
    """qh_buildtracing: traces and reports the progress of qh_addpoint and resets the visit ids."""
    var dist: Float64
    var cpu: Float64
    var total: Int32
    qh[].old_randomdist = qh[].RANDOMdist
    qh[].RANDOMdist = False
    if not furthest:
        var tp = local_tm()
        cpu = Float64(cpu_clock()) - Float64(qh[].hulltime)
        cpu /= SECticks
        total = zval_(qh, Ztotmerge) - zval_(qh, Zcyclehorizon) + zval_(qh, Zcyclefacettot)
        fprintf(qh, 8118, ferr(qh).address, cformat("\nAt %02d:%02d:%02d & %2.5g CPU secs, qhull has created %d facets and merged %d.\n The current hull contains %d facets and %d vertices.  Last point was p%d\n"), Int32(tp[2]), Int32(tp[1]), Int32(tp[0]), Float64(cpu), Int32(qh[].facet_id - 1), Int32(total), Int32(qh[].num_facets), Int32(qh[].num_vertices), Int32(qh[].furthest_id))
        return
    var furthestid = point_id(qh, furthest)
    if qh[].TRACEpoint == furthestid:
        if tracing(qh, 1):
            fprintf(qh, 1053, ferr(qh).address, cformat("qh_buildtracing: start trace T%d for point TP%d above facet f%d\n"), Int32(qh[].TRACElevel), Int32(furthestid), Int32(facet_id(facet)))
        qh[].IStracing = qh[].TRACElevel
        qh[].qhmem.IStracing = qh[].TRACElevel
    elif qh[].TRACEpoint != qh_IDnone and qh[].TRACEdist < REALmax / 2:
        qh[].IStracing = 0
        qh[].qhmem.IStracing = 0
    if (qh[].REPORTfreq != 0
            and qh[].facet_id - 1 > UInt32(qh[].lastreport) + UInt32(qh[].REPORTfreq)):
        qh[].lastreport = qh[].facet_id - 1
        var tp = local_tm()
        cpu = Float64(cpu_clock()) - Float64(qh[].hulltime)
        cpu /= SECticks
        total = zval_(qh, Ztotmerge) - zval_(qh, Zcyclehorizon) + zval_(qh, Zcyclefacettot)
        zinc_(qh, Zdistio)
        dist = distplane_value(qh, furthest, facet)
        fprintf(qh, 8119, ferr(qh).address, cformat("\nAt %02d:%02d:%02d & %2.5g CPU secs, qhull has created %d facets and merged %d.\n The current hull contains %d facets and %d vertices.  There are %d\n outside points.  Next is point p%d(v%d), %2.2g above f%d.\n"), Int32(tp[2]), Int32(tp[1]), Int32(tp[0]), Float64(cpu), Int32(qh[].facet_id - 1), Int32(total), Int32(qh[].num_facets), Int32(qh[].num_vertices), Int32(qh[].num_outside + 1), Int32(furthestid), Int32(qh[].vertex_id), Float64(dist), Int32(getid_(facet)))
    elif qh[].IStracing >= 1:
        cpu = Float64(cpu_clock()) - Float64(qh[].hulltime)
        cpu /= SECticks
        dist = distplane_value(qh, furthest, facet)
        fprintf(qh, 1049, ferr(qh).address, cformat("qh_addpoint: add p%d(v%d) %2.2g above f%d to hull of %d facets, %d merges, %d outside at %4.4g CPU secs.  Previous p%d(v%d) delta %4.4g CPU, %d facets, %d merges, %d hyperplanes, %d distplanes, %d retries\n"), Int32(furthestid), Int32(qh[].vertex_id), Float64(dist), Int32(getid_(facet)), Int32(qh[].num_facets), Int32(zval_(qh, Ztotmerge)), Int32(qh[].num_outside + 1), Float64(cpu), Int32(qh[].furthest_id), Int32(qh[].vertex_id - 1), Float64(cpu - qh[].lastcpu), Int32(qh[].num_facets - qh[].lastfacets), Int32(zval_(qh, Ztotmerge) - qh[].lastmerges), Int32(zval_(qh, Zsetplane) - qh[].lastplanes), Int32(zval_(qh, Zdistplane) - qh[].lastdist), Int32(qh[].retry_addpoint))
        qh[].lastcpu = cpu
        qh[].lastfacets = qh[].num_facets
        qh[].lastmerges = zval_(qh, Ztotmerge)
        qh[].lastplanes = zval_(qh, Zsetplane)
        qh[].lastdist = zval_(qh, Zdistplane)
    zmax_(qh, Zvisit2max, half_int(qh[].visit_id))
    if qh[].visit_id > UInt32(INT_MAX):
        zinc_(qh, Zvisit)
        if not checklists(qh, qh[].facet_list):
            fprintf(qh, 6370, ferr(qh).address, cformat("qhull internal error: qh_checklists failed on reset of qh.visit_id %u\n"), UInt32(qh[].visit_id))
            errexit(qh, qh_ERRqhull)
        qh[].visit_id = 0
        var f = qh[].facet_list
        while f and f[].next:
            f[].visitid = 0
            f = f[].next
    zmax_(qh, Zvvisit2max, half_int(qh[].vertex_visit))
    if qh[].vertex_visit > UInt32(INT_MAX):
        zinc_(qh, Zvvisit)
        if qh[].visit_id != 0 and not checklists(qh, qh[].facet_list):
            fprintf(qh, 6371, ferr(qh).address, cformat("qhull internal error: qh_checklists failed on reset of qh.vertex_visit %u\n"), UInt32(qh[].vertex_visit))
            errexit(qh, qh_ERRqhull)
        qh[].vertex_visit = 0
        var vertex = qh[].vertex_list
        while vertex and vertex[].next:
            vertex[].visitid = 0
            vertex = vertex[].next
    qh[].furthest_id = furthestid
    qh[].RANDOMdist = qh[].old_randomdist


def errexit2(qh: Ref[QhT], exitcode: Int32, facet: Ref[Facet], otherfacet: Ref[Facet]) raises QhullFailure:
    """qh_errexit2: reports facet and otherfacet, then qh_errexit."""
    qh[].tracefacet = None
    qh[].traceridge = None
    qh[].tracevertex = None
    errprint(qh, cstr("ERRONEOUS"), facet, otherfacet, None, None)
    errexit(qh, exitcode)


def findhorizon(qh: Ref[QhT], point: Ref[Float64], facet: Ref[Facet], mut goodvisible: Int32, mut goodhorizon: Int32) raises QhullFailure:
    """qh_findhorizon: the visible facets of point (qh.visible_list) and the horizon facets around them."""
    var numhorizon: Int32 = 0
    var coplanar: Int32 = 0
    var dist: Float64
    if tracing(qh, 1):
        fprintf(qh, 1040, ferr(qh).address, cformat("qh_findhorizon: find horizon for point p%d facet f%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)))
    goodvisible = 0
    goodhorizon = 0
    zinc_(qh, Ztotvisible)
    removefacet(qh, facet)
    appendfacet(qh, facet)
    qh[].num_visible = 1
    if facet[].has(Facet.GOOD):
        goodvisible += 1
    qh[].visible_list = facet
    facet[].put(Facet.VISIBLE, True)
    facet[].f = None
    if qh[].IStracing >= 4:
        errprint(qh, cstr("visible"), facet, None, None, None)
    qh[].visit_id = qh[].visit_id + 1
    var visible = qh[].visible_list
    while visible and visible[].has(Facet.VISIBLE):
        if visible[].has(Facet.TRICOPLANAR) and not qh[].TRInormals:
            fprintf(qh, 6230, ferr(qh).address, cformat("qhull internal error (qh_findhorizon): does not work for tricoplanar facets.  Use option 'Q11'\n"))
            errexit(qh, qh_ERRqhull, visible)
        if set_size(qh, visible[].neighbors) == 0:
            fprintf(qh, 6295, ferr(qh).address, cformat("qhull internal error (qh_findhorizon): visible facet f%d does not have neighbors\n"), Int32(facet_id(visible)))
            errexit(qh, qh_ERRqhull, visible)
        visible[].visitid = qh[].visit_id
        for neighbor in visible[].neighbors:
            if neighbor[].visitid == qh[].visit_id:
                continue
            neighbor[].visitid = qh[].visit_id
            zinc_(qh, Znumvisibility)
            dist = distplane_value(qh, point, neighbor)
            if dist > qh[].MINvisible:
                zinc_(qh, Ztotvisible)
                removefacet(qh, neighbor)
                appendfacet(qh, neighbor)
                neighbor[].put(Facet.VISIBLE, True)
                neighbor[].f = None
                qh[].num_visible = qh[].num_visible + 1
                if neighbor[].has(Facet.GOOD):
                    goodvisible += 1
                if qh[].IStracing >= 4:
                    errprint(qh, cstr("visible"), neighbor, None, None, None)
            else:
                if dist >= -qh[].MAXcoplanar:
                    neighbor[].put(Facet.COPLANARHORIZON, True)
                    zinc_(qh, Zcoplanarhorizon)
                    joggle_restart(qh, "coplanar horizon")
                    coplanar += 1
                    if qh[].MERGING:
                        if dist > 0:
                            if dist > qh[].max_outside:
                                qh[].max_outside = dist
                            if dist > qh[].max_vertex:
                                qh[].max_vertex = dist
                            if dist > neighbor[].maxoutside:
                                neighbor[].maxoutside = dist
                        elif dist < qh[].min_vertex:
                            qh[].min_vertex = dist
                    if tracing(qh, 2):
                        fprintf(qh, 2057, ferr(qh).address, cformat("qh_findhorizon: point p%d is coplanar to horizon f%d, dist=%2.7g < qh->MINvisible(%2.7g)\n"), Int32(pointid(qh, point)), Int32(facet_id(neighbor)), Float64(dist), Float64(qh[].MINvisible))
                else:
                    neighbor[].put(Facet.COPLANARHORIZON, False)
                zinc_(qh, Ztothorizon)
                numhorizon += 1
                if neighbor[].has(Facet.GOOD):
                    goodhorizon += 1
                if qh[].IStracing >= 4:
                    errprint(qh, cstr("horizon"), neighbor, None, None, None)
        visible = visible[].next
    if not numhorizon:
        joggle_restart(qh, "empty horizon")
        fprintf(qh, 6168, ferr(qh).address, cformat("qhull topology error (qh_findhorizon): empty horizon for p%d.  It was above all facets.\n"), Int32(pointid(qh, point)))
        if qh[].num_facets < 100:
            printfacetlist(qh, qh[].facet_list, None, ALL)
        errexit(qh, qh_ERRtopology)
    if tracing(qh, 1):
        fprintf(qh, 1041, ferr(qh).address, cformat("qh_findhorizon: %d horizon facets(good %d), %d visible(good %d), %d coplanar\n"), Int32(numhorizon), Int32(goodhorizon), Int32(qh[].num_visible), Int32(goodvisible), Int32(coplanar))
    if qh[].IStracing >= 4 and qh[].num_facets < 100:
        printlists(qh)


def joggle_restart(qh: Ref[QhT], reason: StaticString) raises QhullFailure:
    joggle_restart(qh, cstr(reason))


def joggle_restart(qh: Ref[QhT], reason: Ref[UInt8]) raises QhullFailure:
    """Request a joggle restart when enabled; reason is a C string."""
    if joggled(qh):
        if qh[].ALLOWrestart and not qh[].PREmerge and not qh[].MERGEexact:
            if tracing(qh, 0):
                fprintf(qh, 26, ferr(qh).address, cformat("qh_joggle_restart: qhull restart because of %s\n"), reason.address)
            raise QhullFailure(qh_ERRprec, True, Ref(to=qh[].restartexit))


def nextfurthest(qh: Ref[QhT], mut visible: Ref[Facet]) raises QhullFailure -> Ref[Float64]:
    """qh_nextfurthest: the next furthest point of an outside set from qh.facet_next, and its facet."""
    var loopcount: Int32 = 0
    while True:
        var facet = qh[].facet_next
        if facet == qh[].facet_tail:
            break
        var overflow = loopcount > qh[].num_facets
        loopcount += 1
        if not facet or overflow:
            fprintf(qh, 6406, ferr(qh).address, cformat("qhull internal error (qh_nextfurthest): null facet or infinite loop detected for qh.facet_next f%d facet_tail f%d\n"), Int32(getid_(facet)), Int32(getid_(qh[].facet_tail)))
            printlists(qh)
            errexit2(qh, qh_ERRqhull, facet, qh[].facet_tail)
        if not facet[].outsideset:
            qh[].facet_next = facet[].next
            continue
        var size = facet[].outsideset.size()
        if not size:
            set_free(qh, facet[].outsideset)
            qh[].facet_next = facet[].next
            continue
        if qh[].NARROWhull:
            if facet[].has(Facet.NOTFURTHEST):
                furthestout(qh, facet)
            _ = set_last(facet[].outsideset)
            var dist = facet[].furthestdist
            if dist < qh[].MINoutside:
                qh[].facet_next = facet[].next
                continue
        if not qh[].RANDOMoutside and not qh[].VIRTUALmemory:
            if qh[].PICKfurthest:
                furthestnext(qh)
                facet = qh[].facet_next
            visible = facet
            return set_dellast(facet[].outsideset)
        if qh[].RANDOMoutside:
            var outcoplanar: Int32 = 0
            if qh[].NARROWhull:
                var f = qh[].facet_list
                while f and f[].next:
                    if f == qh[].facet_next:
                        break
                    if f[].outsideset:
                        outcoplanar += set_size(qh, f[].outsideset)
                    f = f[].next
            var randr = random_int(qh)
            randr = randr / (RANDOM_MAX + 1)
            randr = floor(Float64(qh[].num_outside - outcoplanar) * randr)
            var idx = Int32(randr)
            var f = qh[].facet_next
            while f and f[].next:
                if f[].outsideset:
                    var fsize = f[].outsideset.size()
                    if not fsize:
                        set_free(qh, f[].outsideset)
                    elif fsize > idx:
                        visible = f
                        return set_delnth(qh, f[].outsideset, idx)
                    else:
                        idx -= fsize
                f = f[].next
            fprintf(qh, 6169, ferr(qh).address, cformat("qhull internal error (qh_nextfurthest): num_outside %d is too low\nby at least %d, or a random real %g >= 1.0\n"), Int32(qh[].num_outside), Int32(idx + 1), Float64(randr))
            errexit(qh, qh_ERRqhull)
        else:
            facet = qh[].facet_tail[].previous
            var furthest = set_dellast(facet[].outsideset)
            if not furthest:
                if facet[].outsideset:
                    set_free(qh, facet[].outsideset)
                removefacet(qh, facet)
                prependfacet(qh, facet, qh[].facet_list)
                continue
            visible = facet
            return furthest
    return None


def partitionall(qh: Ref[QhT], vertices: Set[Vertex], points: Ref[Float64], numpoints: Int32) raises QhullFailure:
    """qh_partitionall: partitions all points (except the vertices) into the outside sets of qh.facet_list."""
    var bestdist = -REALmax
    var dist: Float64
    if tracing(qh, 1):
        fprintf(qh, 1042, ferr(qh).address, cformat("qh_partitionall: partition all points into outside sets\n"))
    var pointset = set_temp[Float64](qh, numpoints)
    qh[].num_outside = 0
    var pointp = pointset.slots()
    var point = points
    var i = numpoints
    while i:
        i -= 1
        pointp[] = point
        pointp += 1
        point += Int(qh[].hull_dim)
    set_truncate(qh, pointset, numpoints)
    for vertex in vertices:
        var vid = point_id(qh, vertex[].point)
        if vid >= 0:
            pointset[Int(vid)] = None
    var id = point_id(qh, qh[].GOODpointp)
    if id >= 0 and qh[].STOPcone - 1 != id and -qh[].STOPpoint - 1 != id:
        pointset[Int(id)] = None
    if qh[].GOODvertexp and qh[].ONLYgood and not qh[].MERGING:
        id = point_id(qh, qh[].GOODvertexp)
        if id >= 0:
            pointset[Int(id)] = None
    if not qh[].BESToutside:
        var distoutside = dist_outside(qh)
        zval_(qh, Ztotpartition) = qh[].num_points - qh[].hull_dim - 1
        var remaining = qh[].num_facets
        var point_end = numpoints
        var facet = qh[].facet_list
        while facet and facet[].next:
            var size = point_end // remaining + 100
            remaining -= 1
            facet[].outsideset = set_new[Float64](qh, size)
            var bestpoint = Ref[Float64]()
            point_end = 0
            var point_n = set_size(qh, pointset)
            for point_i in range(Int(point_n)):
                var p = pointset[point_i]
                if p:
                    zinc_(qh, Zpartitionall)
                    dist = distplane_value(qh, p, facet)
                    if dist < distoutside:
                        pointset[Int(point_end)] = p
                        point_end += 1
                    else:
                        qh[].num_outside = qh[].num_outside + 1
                        if not bestpoint:
                            bestpoint = p
                            bestdist = dist
                        elif dist > bestdist:
                            set_append(qh, facet[].outsideset, bestpoint)
                            bestpoint = p
                            bestdist = dist
                        else:
                            set_append(qh, facet[].outsideset, p)
            if bestpoint:
                set_append(qh, facet[].outsideset, bestpoint)
                facet[].furthestdist = bestdist
            else:
                set_free(qh, facet[].outsideset)
            set_truncate(qh, pointset, point_end)
            facet = facet[].next
    if (qh[].BESToutside or qh[].MERGING or qh[].KEEPcoplanar
            or qh[].KEEPinside or qh[].KEEPnearinside):
        qh[].findbestnew = True
        var point_n = set_size(qh, pointset)
        for point_i in range(Int(point_n)):
            var p = pointset[point_i]
            if p:
                partitionpoint(qh, p, qh[].facet_list)
        qh[].findbestnew = False
    zadd_(qh, Zpartitionall, zval_(qh, Zpartition))
    zval_(qh, Zpartition) = 0
    set_tempfree(qh, pointset)
    if qh[].IStracing >= 4:
        printfacetlist(qh, qh[].facet_list, None, ALL)


def partitioncoplanar(qh: Ref[QhT], point: Ref[Float64], facet: Ref[Facet], dist: Optional[Float64], allnew: Bool) raises QhullFailure:
    """qh_partitioncoplanar: partitions coplanar point into a coplanar set (dist is None for a NULL realT*)."""
    var bestfacet: Ref[Facet]
    var bestdist = Float64(0)
    var nearest: Float64 = 0
    var dist2: Float64 = 0
    var numpart = Int32(0)
    var isoutside = CBool(False)
    var repartition = False
    if tracing(qh, 4):
        fprintf(qh, 4090, ferr(qh).address, cformat("qh_partitioncoplanar: partition coplanar point p%d starting with f%d dist? %2.2g, allnew? %d, gh.repart_facetid f%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Float64(dist.value() if dist else 0.0), Int32(allnew), Int32(qh[].repart_facetid))
    qh[].WAScoplanar = True
    if not dist:
        if allnew:
            bestfacet = findbestnew(qh, point, facet, bestdist, ALL, maybe(isoutside), numpart)
        else:
            bestfacet = findbest(qh, point, facet, ALL, False, Bool(qh[].DELAUNAY), bestdist,
                                 maybe(isoutside), numpart)
        zinc_(qh, Ztotpartcoplanar)
        zadd_(qh, Zpartcoplanar, numpart)
        if not qh[].DELAUNAY and not qh[].KEEPinside:
            if qh[].KEEPnearinside:
                if bestdist < -qh[].NEARinside:
                    zinc_(qh, Zcoplanarinside)
                    if tracing(qh, 4):
                        fprintf(qh, 4062, ferr(qh).address, cformat("qh_partitioncoplanar: point p%d is more than near-inside facet f%d dist %2.2g allnew? %d\n"), Int32(pointid(qh, point)), Int32(facet_id(bestfacet)), Float64(bestdist), Int32(allnew))
                    qh[].repart_facetid = 0
                    return
            elif bestdist < -qh[].MAXcoplanar:
                if tracing(qh, 4):
                    fprintf(qh, 4063, ferr(qh).address, cformat("qh_partitioncoplanar: point p%d is inside facet f%d dist %2.2g allnew? %d\n"), Int32(pointid(qh, point)), Int32(facet_id(bestfacet)), Float64(bestdist), Int32(allnew))
                zinc_(qh, Zcoplanarinside)
                qh[].repart_facetid = 0
                return
    else:
        bestfacet = facet
        bestdist = dist.value()
    if bestfacet[].has(Facet.VISIBLE):
        fprintf(qh, 6405, ferr(qh).address, cformat("qhull internal error (qh_partitioncoplanar): cannot partition coplanar p%d of f%d into visible facet f%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Int32(facet_id(bestfacet)))
        errexit2(qh, qh_ERRqhull, facet, bestfacet)
    if bestdist > qh[].max_outside:
        if not dist and facet != bestfacet:
            zinc_(qh, Zpartangle)
            var angle = getangle(qh, facet[].normal, bestfacet[].normal)
            if angle < 0:
                _ = vertex_bestdist(qh, bestfacet[].vertices)
                zinc_(qh, Zpartcorner)
                if tracing(qh, 2):
                    fprintf(qh, 2058, ferr(qh).address, cformat("qh_partitioncoplanar: repartition coplanar point p%d from f%d as an outside point above corner facet f%d dist %2.2g with angle %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Int32(facet_id(bestfacet)), Float64(bestdist), Float64(angle))
                repartition = True
        if not repartition:
            if bestdist > qh[].MAXoutside * qh_RATIOcoplanaroutside:
                nearest = vertex_bestdist(qh, bestfacet[].vertices)
                if facet[].id == bestfacet[].id:
                    if facet[].id == qh[].repart_facetid:
                        fprintf(qh, 6404, ferr(qh).address, cformat("Qhull internal error (qh_partitioncoplanar): infinite loop due to recursive call to qh_partitionpoint.  Repartition point p%d from f%d as a outside point dist %2.2g nearest vertices %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Float64(bestdist), Float64(nearest))
                        errexit(qh, qh_ERRqhull, facet)
                    qh[].repart_facetid = facet[].id
                if point == qh[].coplanar_apex:
                    fprintf(qh, 6425, ferr(qh).address, cformat("Qhull topology error (qh_partitioncoplanar): can not repartition coplanar point p%d from f%d as outside point above f%d.  It previously failed to form a cone of facets, dist %2.2g, nearest vertices %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Int32(facet_id(bestfacet)), Float64(bestdist), Float64(nearest))
                    errexit(qh, qh_ERRtopology, facet)
                if nearest < 2 * qh[].MAXoutside * qh_RATIOcoplanaroutside:
                    zinc_(qh, Zparttwisted)
                    fprintf(qh, 7085, ferr(qh).address, cformat("Qhull precision warning: repartition coplanar point p%d from f%d as an outside point above twisted facet f%d dist %2.2g nearest vertices %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Int32(facet_id(bestfacet)), Float64(bestdist), Float64(nearest))
                else:
                    zinc_(qh, Zparthidden)
                    fprintf(qh, 7086, ferr(qh).address, cformat("Qhull precision warning: repartition coplanar point p%d from f%d as an outside point above hidden facet f%d dist %2.2g nearest vertices %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Int32(facet_id(bestfacet)), Float64(bestdist), Float64(nearest))
                repartition = True
        if repartition:
            var oldfindbest = Bool(qh[].findbestnew)
            qh[].findbestnew = False
            partitionpoint(qh, point, bestfacet)
            qh[].findbestnew = oldfindbest
            qh[].repart_facetid = 0
            return
        qh[].repart_facetid = 0
        qh[].max_outside = bestdist
        if bestdist > qh[].TRACEdist or qh[].IStracing >= 3:
            fprintf(qh, 3041, ferr(qh).address, cformat("qh_partitioncoplanar: == p%d from f%d increases qh.max_outside to %2.2g of f%d last p%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Float64(bestdist), Int32(facet_id(bestfacet)), Int32(qh[].furthest_id))
            errprint(qh, cstr("DISTANT"), facet, bestfacet, None, None)
    if qh[].KEEPcoplanar or qh[].KEEPinside or qh[].KEEPnearinside:
        var oldfurthest = set_last(bestfacet[].coplanarset)
        if oldfurthest:
            zinc_(qh, Zcomputefurthest)
            dist2 = distplane_value(qh, oldfurthest, bestfacet)
        if not oldfurthest or dist2 < bestdist:
            set_append(qh, bestfacet[].coplanarset, point)
        else:
            set_append2ndlast(qh, bestfacet[].coplanarset, point)
    if tracing(qh, 4):
        fprintf(qh, 4064, ferr(qh).address, cformat("qh_partitioncoplanar: point p%d is coplanar with facet f%d (or inside) dist %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(bestfacet)), Float64(bestdist))


def partitionpoint(qh: Ref[QhT], point: Ref[Float64], facet: Ref[Facet]) raises QhullFailure:
    """qh_partitionpoint: assigns point to an outside set, a coplanar set, or drops it."""
    var bestdist = Float64(0)
    var isoutside_c = CBool(False)
    var numpart = Int32(0)
    var isnewoutside = False
    var bestfacet: Ref[Facet]
    if qh[].findbestnew:
        bestfacet = findbestnew(qh, point, facet, bestdist, Bool(qh[].BESToutside), maybe(isoutside_c),
                                numpart)
    else:
        bestfacet = findbest(qh, point, facet, Bool(qh[].BESToutside), ISnewfacets, False, bestdist,
                             maybe(isoutside_c), numpart)
    var isoutside = Bool(isoutside_c)
    zinc_(qh, Ztotpartition)
    zadd_(qh, Zpartition, numpart)
    if bestfacet[].has(Facet.VISIBLE):
        fprintf(qh, 6293, ferr(qh).address, cformat("qhull internal error (qh_partitionpoint): cannot partition p%d of f%d into visible facet f%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)), Int32(facet_id(bestfacet)))
        errexit2(qh, qh_ERRqhull, facet, bestfacet)
    if qh[].NARROWhull:
        if qh[].DELAUNAY and not isoutside and bestdist >= -qh[].MAXcoplanar:
            joggle_restart(qh, "nearly incident point (narrow hull)")
        if qh[].KEEPnearinside:
            if bestdist >= -qh[].NEARinside:
                isoutside = True
        elif bestdist >= -qh[].MAXcoplanar:
            isoutside = True
    if isoutside:
        if not bestfacet[].outsideset or not set_last(bestfacet[].outsideset):
            set_append(qh, bestfacet[].outsideset, point)
            if not qh[].NARROWhull or bestdist > qh[].MINoutside:
                isnewoutside = True
            bestfacet[].furthestdist = bestdist
        else:
            var previousdist = bestfacet[].furthestdist
            if previousdist < bestdist:
                set_append(qh, bestfacet[].outsideset, point)
                bestfacet[].furthestdist = bestdist
                if (qh[].NARROWhull and previousdist < qh[].MINoutside
                        and bestdist >= qh[].MINoutside):
                    isnewoutside = True
            else:
                set_append2ndlast(qh, bestfacet[].outsideset, point)
        if isnewoutside and qh[].facet_next != bestfacet:
            if bestfacet[].has(Facet.NEWFACET):
                if qh[].facet_next[].has(Facet.NEWFACET):
                    qh[].facet_next = qh[].newfacet_list
            else:
                removefacet(qh, bestfacet)
                appendfacet(qh, bestfacet)
                if qh[].newfacet_list:
                    bestfacet[].put(Facet.NEWFACET, True)
        qh[].num_outside = qh[].num_outside + 1
        if tracing(qh, 4):
            fprintf(qh, 4065, ferr(qh).address, cformat("qh_partitionpoint: point p%d is outside facet f%d newfacet? %d, newoutside? %d (or narrowhull)\n"), Int32(pointid(qh, point)), Int32(facet_id(bestfacet)), Int32(Int(bestfacet[].has(Facet.NEWFACET))), Int32(Int(isnewoutside)))
    elif qh[].DELAUNAY or bestdist >= -qh[].MAXcoplanar:
        if qh[].DELAUNAY:
            joggle_restart(qh, "nearly incident point")
        zinc_(qh, Zcoplanarpart)
        if qh[].KEEPcoplanar or qh[].KEEPnearinside or bestdist > qh[].max_outside:
            partitioncoplanar(qh, point, bestfacet, bestdist, Bool(qh[].findbestnew))
        else:
            if tracing(qh, 4):
                fprintf(qh, 4066, ferr(qh).address, cformat("qh_partitionpoint: point p%d is coplanar to facet f%d (dropped)\n"), Int32(pointid(qh, point)), Int32(facet_id(bestfacet)))
    elif qh[].KEEPnearinside and bestdist >= -qh[].NEARinside:
        zinc_(qh, Zpartnear)
        partitioncoplanar(qh, point, bestfacet, bestdist, Bool(qh[].findbestnew))
    else:
        zinc_(qh, Zpartinside)
        if tracing(qh, 4):
            fprintf(qh, 4067, ferr(qh).address, cformat("qh_partitionpoint: point p%d is inside all facets, closest to f%d dist %2.2g\n"), Int32(pointid(qh, point)), Int32(facet_id(bestfacet)), Float64(bestdist))
        if qh[].KEEPinside:
            partitioncoplanar(qh, point, bestfacet, bestdist, Bool(qh[].findbestnew))


def partitionvisible(qh: Ref[QhT], allpoints: Bool, mut numoutside: Int32) raises QhullFailure:
    """qh_partitionvisible: partitions the outside and coplanar points of qh.visible_list and the deleted
    vertices into the new facets."""
    var coplanar: Int32 = 0
    if tracing(qh, 3):
        fprintf(qh, 3042, ferr(qh).address, cformat("qh_partitionvisible: partition outside and coplanar points of visible and merged facets f%d into new facets f%d\n"), Int32(facet_id(qh[].visible_list)), Int32(facet_id(qh[].newfacet_list)))
    if qh[].ONLYmax:
        if qh[].max_vertex > qh[].MINoutside:
            qh[].MINoutside = qh[].max_vertex
    numoutside = 0
    var visible = qh[].visible_list
    while visible and visible[].has(Facet.VISIBLE):
        if not visible[].outsideset and not visible[].coplanarset:
            visible = visible[].next
            continue
        var newfacet = getreplacement(qh, visible)
        if not newfacet:
            newfacet = qh[].newfacet_list
        if not newfacet[].next:
            fprintf(qh, 6170, ferr(qh).address, cformat("qhull topology error (qh_partitionvisible): all new facets deleted as\n       degenerate facets. Can not continue.\n"))
            errexit(qh, qh_ERRtopology)
        if visible[].outsideset:
            var size = set_size(qh, visible[].outsideset)
            numoutside += size
            qh[].num_outside = qh[].num_outside - size
            for point in visible[].outsideset:
                partitionpoint(qh, point, newfacet)
        if visible[].coplanarset and (qh[].KEEPcoplanar or qh[].KEEPinside or qh[].KEEPnearinside):
            var size = set_size(qh, visible[].coplanarset)
            coplanar += size
            for point in visible[].coplanarset:
                if allpoints:
                    partitionpoint(qh, point, newfacet)
                else:
                    partitioncoplanar(qh, point, newfacet, None, Bool(qh[].findbestnew))
        visible = visible[].next
    var delsize = set_size(qh, qh[].del_vertices)
    if delsize > 0:
        if tracing(qh, 3):
            fprintf(qh, 3049, ferr(qh).address, cformat("qh_partitionvisible: partition %d deleted vertices as coplanar? %d points into new facets f%d\n"), Int32(delsize), Int32(Int(not allpoints)), Int32(facet_id(qh[].newfacet_list)))
        for vertex in qh[].del_vertices:
            if vertex[].point and not vertex[].has(Vertex.PARTITIONED):
                if not qh[].newfacet_list or qh[].newfacet_list == qh[].facet_tail:
                    fprintf(qh, 6284, ferr(qh).address, cformat("qhull internal error (qh_partitionvisible): all new facets deleted or none defined.  Can not partition deleted v%d.\n"), Int32(vertex_id(vertex)))
                    errexit(qh, qh_ERRqhull)
                if allpoints:
                    partitionpoint(qh, vertex[].point, qh[].newfacet_list)
                else:
                    partitioncoplanar(qh, vertex[].point, qh[].newfacet_list, None, ALL)
                vertex[].put(Vertex.PARTITIONED, True)
    if tracing(qh, 1):
        fprintf(qh, 1043, ferr(qh).address, cformat("qh_partitionvisible: partitioned %d points from outsidesets, %d points from coplanarsets, and %d deleted vertices\n"), Int32(numoutside), Int32(coplanar), Int32(delsize))


def printsummary(qh: Ref[QhT], fp: Ref[NoneType]) raises QhullFailure:
    """qh_printsummary: prints the summary of the hull and the main statistics to fp."""
    var outerplane = Float64(0)
    var innerplane = Float64(0)
    var numcoplanars: Int32 = 0
    var nonsimplicial: Int32 = 0
    var numdelaunay: Int32 = 0
    var numdel = zval_(qh, Zdelvertextot)
    var numtricoplanars: Int32 = 0
    var size = qh[].num_points + set_size(qh, qh[].other_points)
    var numvertices = qh[].num_vertices - set_size(qh, qh[].del_vertices)
    var id = point_id(qh, qh[].GOODpointp)
    if not checklists(qh, qh[].facet_list) and not qh[].ERREXITcalled:
        fprintf(qh, 6372, fp.address, cformat("qhull internal error: qh_checklists failed at qh_printsummary\n"))
        if qh[].num_facets < 4000:
            printlists(qh)
        errexit(qh, qh_ERRqhull)
    if qh[].DELAUNAY and qh[].ERREXITcalled:
        var facet = qh[].facet_list
        while facet and facet[].next:
            if facet[].has(Facet.VISIBLE):
                facet[].put(Facet.GOOD, False)
            elif facet[].has(Facet.GOOD):
                if facet[].normal and not inthresholds(qh, facet[].normal, None):
                    facet[].put(Facet.GOOD, False)
                else:
                    numdelaunay += 1
            facet = facet[].next
        qh[].num_good = numdelaunay
    var facet = qh[].facet_list
    while facet and facet[].next:
        if facet[].coplanarset:
            numcoplanars += set_size(qh, facet[].coplanarset)
        if facet[].has(Facet.GOOD):
            if facet[].has(Facet.SIMPLICIAL):
                if facet[].has(Facet.KEEPCENTRUM) and facet[].has(Facet.TRICOPLANAR):
                    numtricoplanars += 1
            elif set_size(qh, facet[].vertices) != qh[].hull_dim:
                nonsimplicial += 1
        facet = facet[].next
    if id >= 0 and qh[].STOPcone - 1 != id and -qh[].STOPpoint - 1 != id:
        size -= 1
    if qh[].STOPadd != 0 or qh[].STOPcone != 0 or qh[].STOPpoint != 0:
        fprintf(qh, 9288, fp.address, cformat("\nEarly exit due to 'TAn', 'TVn', 'TCn', 'TRn', or precision error with 'QJn'."))
    var goodused = False
    if qh[].ERREXITcalled:
        pass
    elif qh[].UPPERdelaunay:
        if qh[].GOODvertex or qh[].GOODpoint or qh[].SPLITthresholds:
            goodused = True
    elif qh[].DELAUNAY:
        if qh[].GOODvertex or qh[].GOODpoint or qh[].GOODthreshold:
            goodused = True
    elif qh[].num_good > 0 or qh[].GOODthreshold:
        goodused = True
    var nummerged = zval_(qh, Ztotmerge) - zval_(qh, Zcyclehorizon) + zval_(qh, Zcyclefacettot)
    var good = Int64(cstr(" 'good'").address) if goodused else Int64(cstr("").address)
    var hull_dim = Int64(qh[].hull_dim)
    if qh[].VORONOI:
        if qh[].UPPERdelaunay:
            fprintf(qh, 9289, fp.address, cformat("\nFurthest-site Voronoi vertices by the convex hull of %d points in %d-d:\n\n"), Int32(size), Int32(hull_dim))
        else:
            fprintf(qh, 9290, fp.address, cformat("\nVoronoi diagram by the convex hull of %d points in %d-d:\n\n"), Int32(size), Int32(hull_dim))
        fprintf(qh, 9291, fp.address, cformat("  Number of Voronoi regions%s: %d\n"), cptr(Int64(cstr(" and at-infinity").address) if qh[].ATinfinity else Int64(cstr("").address)), Int32(numvertices))
        if numdel:
            fprintf(qh, 9292, fp.address, cformat("  Total number of deleted points due to merging: %d\n"), Int32(numdel))
        if numcoplanars - numdel > 0:
            fprintf(qh, 9293, fp.address, cformat("  Number of nearly incident points: %d\n"), Int32(numcoplanars - numdel))
        elif size - numvertices - numdel > 0:
            fprintf(qh, 9294, fp.address, cformat("  Total number of nearly incident points: %d\n"), Int32(size - numvertices - numdel))
        fprintf(qh, 9295, fp.address, cformat("  Number of%s Voronoi vertices: %d\n"), cptr(good), Int32(qh[].num_good))
        if nonsimplicial:
            fprintf(qh, 9296, fp.address, cformat("  Number of%s non-simplicial Voronoi vertices: %d\n"), cptr(good), Int32(nonsimplicial))
    elif qh[].DELAUNAY:
        if qh[].UPPERdelaunay:
            fprintf(qh, 9297, fp.address, cformat("\nFurthest-site Delaunay triangulation by the convex hull of %d points in %d-d:\n\n"), Int32(size), Int32(hull_dim))
        else:
            fprintf(qh, 9298, fp.address, cformat("\nDelaunay triangulation by the convex hull of %d points in %d-d:\n\n"), Int32(size), Int32(hull_dim))
        fprintf(qh, 9299, fp.address, cformat("  Number of input sites%s: %d\n"), cptr(Int64(cstr(" and at-infinity").address) if qh[].ATinfinity else Int64(cstr("").address)), Int32(numvertices))
        if numdel:
            fprintf(qh, 9300, fp.address, cformat("  Total number of deleted points due to merging: %d\n"), Int32(numdel))
        if numcoplanars - numdel > 0:
            fprintf(qh, 9301, fp.address, cformat("  Number of nearly incident points: %d\n"), Int32(numcoplanars - numdel))
        elif size - numvertices - numdel > 0:
            fprintf(qh, 9302, fp.address, cformat("  Total number of nearly incident points: %d\n"), Int32(size - numvertices - numdel))
        fprintf(qh, 9303, fp.address, cformat("  Number of%s Delaunay regions: %d\n"), cptr(good), Int32(qh[].num_good))
        if nonsimplicial:
            fprintf(qh, 9304, fp.address, cformat("  Number of%s non-simplicial Delaunay regions: %d\n"), cptr(good), Int32(nonsimplicial))
    elif qh[].HALFspace:
        fprintf(qh, 9305, fp.address, cformat("\nHalfspace intersection by the convex hull of %d points in %d-d:\n\n"), Int32(size), Int32(hull_dim))
        fprintf(qh, 9306, fp.address, cformat("  Number of halfspaces: %d\n"), Int32(size))
        fprintf(qh, 9307, fp.address, cformat("  Number of non-redundant halfspaces: %d\n"), Int32(numvertices))
        if numcoplanars:
            var s: Ref[UInt8]
            if qh[].KEEPinside and qh[].KEEPcoplanar:
                s = cstr("similar and redundant")
            elif qh[].KEEPinside:
                s = cstr("redundant")
            else:
                s = cstr("similar")
            fprintf(qh, 9308, fp.address, cformat("  Number of %s halfspaces: %d\n"), s.address, Int32(numcoplanars))
        fprintf(qh, 9309, fp.address, cformat("  Number of intersection points: %d\n"), Int32(qh[].num_facets - qh[].num_visible))
        if goodused:
            fprintf(qh, 9310, fp.address, cformat("  Number of 'good' intersection points: %d\n"), Int32(qh[].num_good))
        if nonsimplicial:
            fprintf(qh, 9311, fp.address, cformat("  Number of%s non-simplicial intersection points: %d\n"), cptr(good), Int32(nonsimplicial))
    else:
        fprintf(qh, 9312, fp.address, cformat("\nConvex hull of %d points in %d-d:\n\n"), Int32(size), Int32(hull_dim))
        fprintf(qh, 9313, fp.address, cformat("  Number of vertices: %d\n"), Int32(numvertices))
        if numcoplanars:
            var s: Ref[UInt8]
            if qh[].KEEPinside and qh[].KEEPcoplanar:
                s = cstr("coplanar and interior")
            elif qh[].KEEPinside:
                s = cstr("interior")
            else:
                s = cstr("coplanar")
            fprintf(qh, 9314, fp.address, cformat("  Number of %s points: %d\n"), s.address, Int32(numcoplanars))
        fprintf(qh, 9315, fp.address, cformat("  Number of facets: %d\n"), Int32(qh[].num_facets - qh[].num_visible))
        if goodused:
            fprintf(qh, 9316, fp.address, cformat("  Number of 'good' facets: %d\n"), Int32(qh[].num_good))
        if nonsimplicial:
            fprintf(qh, 9317, fp.address, cformat("  Number of%s non-simplicial facets: %d\n"), cptr(good), Int32(nonsimplicial))
    if numtricoplanars:
        fprintf(qh, 9318, fp.address, cformat("  Number of triangulated facets: %d\n"), Int32(numtricoplanars))
    fprintf(qh, 9319, fp.address, cformat("\nStatistics for: %s | %s"), Ref(to=qh[].rbox_command[0]).address, Ref(to=qh[].qhull_command[0]).address)
    if qh[].ROTATErandom != INT_MIN:
        fprintf(qh, 9320, fp.address, cformat(" QR%d\n\n"), Int32(qh[].ROTATErandom))
    else:
        fprintf(qh, 9321, fp.address, cformat("\n\n"))
    fprintf(qh, 9322, fp.address, cformat("  Number of points processed: %d\n"), Int32(zval_(qh, Zprocessed)))
    fprintf(qh, 9323, fp.address, cformat("  Number of hyperplanes created: %d\n"), Int32(zval_(qh, Zsetplane)))
    if qh[].DELAUNAY:
        fprintf(qh, 9324, fp.address, cformat("  Number of facets in hull: %d\n"), Int32(qh[].num_facets - qh[].num_visible))
    fprintf(qh, 9325, fp.address, cformat("  Number of distance tests for qhull: %d\n"), Int32(zval_(qh, Zpartition) + zval_(qh, Zpartitionall) + zval_(qh, Znumvisibility)
                  + zval_(qh, Zpartcoplanar)))
    if nummerged:
        fprintf(qh, 9330, fp.address, cformat("  Number of distance tests for merging: %d\n"), Int32(zval_(qh, Zbestdist) + zval_(qh, Zcentrumtests) + zval_(qh, Zvertextests)
                      + zval_(qh, Zdistcheck) + zval_(qh, Zdistzero)))
        fprintf(qh, 9331, fp.address, cformat("  Number of distance tests for checking: %d\n"), Int32(zval_(qh, Zcheckpart) + zval_(qh, Zdistconvex)))
        fprintf(qh, 9332, fp.address, cformat("  Number of merged facets: %d\n"), Int32(nummerged))
    var numpinched = zval_(qh, Zpinchduplicate) + zval_(qh, Zpinchedvertex)
    if numpinched:
        fprintf(qh, 9375, fp.address, cformat("  Number of merged pinched vertices: %d\n"), Int32(numpinched))
    if not qh[].RANDOMoutside and qh[].QHULLfinished:
        var cpu = Float64(qh[].hulltime)
        cpu /= SECticks
        wval_(qh, Wcpu) = cpu
        fprintf(qh, 9333, fp.address, cformat("  CPU seconds to compute hull (after input): %2.4g\n"), Float64(cpu))
    if qh[].RERUN != 0:
        if not qh[].PREmerge and not qh[].MERGEexact:
            fprintf(qh, 9334, fp.address, cformat("  Percentage of runs with precision errors: %4.1f\n"), Float64(Float64(zval_(qh, Zretry)) * 100.0 / Float64(qh[].build_cnt)))
    elif joggled(qh):
        if zval_(qh, Zretry):
            fprintf(qh, 9335, fp.address, cformat("  After %d retries, input joggled by: %2.2g\n"), Int32(zval_(qh, Zretry)), Float64(qh[].JOGGLEmax))
        else:
            fprintf(qh, 9336, fp.address, cformat("  Input joggled by: %2.2g\n"), Float64(qh[].JOGGLEmax))
    if qh[].totarea != 0.0:
        fprintf(qh, 9337, fp.address, cformat("  %s facet area:   %2.8g\n"), cptr(Int64(cstr("Approximate").address) if zval_(qh, Ztotmerge) else Int64(cstr("Total").address)), Float64(qh[].totarea))
    if qh[].totvol != 0.0:
        fprintf(qh, 9338, fp.address, cformat("  %s volume:       %2.8g\n"), cptr(Int64(cstr("Approximate").address) if zval_(qh, Ztotmerge) else Int64(cstr("Total").address)), Float64(qh[].totvol))
    if qh[].MERGING:
        outerinner(qh, None, maybe(outerplane), maybe(innerplane))
        if outerplane > 2 * qh[].DISTround:
            fprintf(qh, 9339, fp.address, cformat("  Maximum distance of point above facet: %2.2g"), Float64(outerplane))
            var ratio = outerplane / (qh[].ONEmerge + qh[].DISTround)
            if (ratio > 0.05 and 2 * qh[].ONEmerge > qh[].MINoutside
                    and qh[].JOGGLEmax > REALmax / 2):
                fprintf(qh, 9340, fp.address, cformat(" (%.1fx)\n"), Float64(ratio))
            else:
                fprintf(qh, 9341, fp.address, cformat("\n"))
        if innerplane < -2 * qh[].DISTround:
            fprintf(qh, 9342, fp.address, cformat("  Maximum distance of vertex below facet: %2.2g"), Float64(innerplane))
            var ratio = -innerplane / (qh[].ONEmerge + qh[].DISTround)
            if ratio > 0.05 and qh[].JOGGLEmax > REALmax / 2:
                fprintf(qh, 9343, fp.address, cformat(" (%.1fx)\n"), Float64(ratio))
            else:
                fprintf(qh, 9344, fp.address, cformat("\n"))
    fprintf(qh, 9345, fp.address, cformat("\n"))

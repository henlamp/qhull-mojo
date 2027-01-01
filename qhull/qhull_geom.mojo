# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Facet distances, hyperplanes, normalization and centers (geom_r.c)."""
from cstdio import cformat
from qhull_errors import QhullFailure
from std.math import sqrt
from std.memory import Pointer
from std.sys.info import simd_width_of
from qhull import Maybe, cstr, errexit, fprintf, maybe
from qhull_layout import *
from qhull_libqhull import joggle_restart, printsummary
from qhull_geom2 import divzero, maxabsval, orientoutside, pointdist, printmatrix, sharpnewfacets
from qhull_mem import mem_alloc, mem_alloc_quick, mem_free
from qhull_random import random_int, randomfactor, RANDOM_MAX
from qhull_set import set_append, set_dellast, set_index, set_new, set_size, set_temp, set_tempfree
from qhull_user import errprint
from qhull_stat import zval_, wval_, wval_, zinc_, zadd_, zmax_, wadd_, wmin_
from qhull_io import printfacet
from division import guarded_div
from refs import CBool, Ref, Set
from structs import Facet, QhT, Vertex

comptime REAL_1 = "%6.16g "  # qh_REAL_1 (REALfloat 0)
comptime ZERO_DELAUNAY: Float64 = 2.0  # qh_ZEROdelaunay


# --- fields and macros ---

@inline(.always)
def first_(set: UInt64) -> UInt64:
    """The address of the first element of set, NULL for a NULL set (start of a FOREACH loop)."""
    return set.slots() if set else None


@inline(.always)
def facet_id(facet: Ref[Facet]) -> Int64:
    return Int64(Int32(facet[].id))


@inline(.always)
def getid_(facet: Ref[Facet]) -> Int64:
    return facet_id(facet) if facet else -1


@inline(.always)
def fmax_(a: Float64, b: Float64) -> Float64:
    return b if a < b else a


@inline(.always)
def fabs_(a: Float64) -> Float64:
    return -a if a < 0 else a


@inline(.always)
def coord(p: Ref[Float64], k: Int) -> Float64:
    return p[k]


@inline(.always)
def set_coord(p: Ref[Float64], k: Int, value: Float64):
    p[k] = value


@inline(.always)
def row(rows: Ref[Ref[Float64]], i: Int) -> UInt64:
    return rows[i]


@inline(.always)
def use_findbestnew(qh: Ref[QhT]) -> Float64:
    """qh_USEfindbestnew ? 2 : 1."""
    return 2.0 if zval_(qh, Ztotmerge) > 50 else 1.0


@inline(.always)
def search_dist(qh: Ref[QhT]) -> Float64:
    return use_findbestnew(qh) * (qh[].max_outside + 2.0 * qh[].DISTround
                                  + fmax_(qh[].MINvisible, qh[].MAXcoplanar))


@inline(.always)
def dist_outside(qh: Ref[QhT]) -> Float64:
    var merging = 2.0 if qh[].MERGING else 1.0
    return use_findbestnew(qh) * fmax_(merging * qh[].MINoutside, qh[].max_outside)


@inline(.always)
def ferr(qh: Ref[QhT]) -> Ref[NoneType]:
    return qh[].ferr


@inline(.always)
def furthest_id(qh: Ref[QhT]) -> Int64:
    return Int64(qh[].furthest_id)


@inline(.always)
def next_visit_id(qh: Ref[QhT]) -> UInt32:
    """++qh->visit_id."""
    var visitid = qh[].visit_id + 1
    qh[].visit_id = visitid
    return visitid


# --- functions of other qhull sources ---

comptime qh_IDnone: Int32 = -3
comptime qh_IDinterior: Int32 = -2


def point_id(qh: Ref[QhT], point: Ref[Float64]) -> Int32:
    """qh_pointid (poly_r.c): the id of a point (its index in qh.first_point, else after num_points in
    qh.other_points); qh_IDnone, qh_IDinterior or qh_IDunknown otherwise."""
    if not point or not qh:
        return qh_IDnone
    elif point == qh[].interior_point:
        return qh_IDinterior
    var first_point = qh[].first_point
    var id: Int64
    if not point < first_point and point < first_point + Int(qh[].num_points * qh[].hull_dim):
        var offset = Int64((point.address - first_point.address)) // 8
        id = offset // Int64(qh[].hull_dim)
    else:
        id = Int64(set_index(qh[].other_points, point))
        if id != -1:
            id += Int64(qh[].num_points)
        else:
            return qh_IDunknown
    return Int32(id)


@inline(.always)
def pointid(qh: Ref[QhT], point: Ref[Float64]) -> Int64:
    return Int64(point_id(qh, point))


# --- distance ---

@inline(.always)
def plane_distance_fixed[dim: Int](point: Ref[Float64], normal: Ref[Float64], offset: Float64) -> Float64:
    var d = offset
    comptime for k in range(dim):
        d = d + point[k] * normal[k]
    return d


@inline(.always)
def plane_distance(dim: Int, point: Ref[Float64], facet: Ref[Facet]) -> Float64:
    """Keep the reference's left-to-right accumulation, including the offset."""
    var normal = facet[].normal
    var offset = facet[].offset
    comptime for k in range(2, 5):
        if dim == k:
            return plane_distance_fixed[k](point, normal, offset)
    var d = offset
    for k in range(dim):
        d = d + point[k] * normal[k]
    return d


@inline(.always)
def distplane_impl[write_out: Bool](qh: Ref[QhT], point: Ref[Float64], facet: Ref[Facet], dist_out: Maybe[Float64]) raises QhullFailure -> Float64:
    var d = plane_distance(Int(qh[].hull_dim), point, facet)
    comptime if write_out:
        dist_out.value()[] = d
    zinc_(qh, Zdistplane)
    var randomdist = Bool(qh[].RANDOMdist)
    if not randomdist and qh[].IStracing < 4:
        return d
    if randomdist:
        var randr = random_int(qh)
        comptime if write_out:
            d = dist_out.value()[]
        d += (2.0 * randr / RANDOM_MAX - 1.0) * qh[].RANDOMfactor * qh[].MAXabs_coord
        comptime if write_out:
            dist_out.value()[] = d
    if qh[].IStracing >= 4:
        fprintf(qh, 8001, ferr(qh).address, cformat("qh_distplane: "))
        comptime if write_out:
            d = dist_out.value()[]
        fprintf(qh, 8002, ferr(qh).address, cformat(REAL_1), Float64(d))
        fprintf(qh, 8003, ferr(qh).address, cformat("from p%d to f%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)))
    return d


@inline(.always)
def distplane(qh: Ref[QhT], point: Ref[Float64], facet: Ref[Facet], mut dist: Float64) raises QhullFailure:
    _ = distplane_impl[True](qh, point, facet, maybe(dist))


@inline(.always)
def distplane_value(qh: Ref[QhT], point: Ref[Float64], facet: Ref[Facet]) raises QhullFailure -> Float64:
    return distplane_impl[False](qh, point, facet, None)


# --- best facet for a point ---

def findbest(qh: Ref[QhT], point: Ref[Float64], startfacet: Ref[Facet], bestoutside: Bool, isnewfacets: Bool,
             noupper: Bool, mut dist: Float64, isoutside: Maybe[CBool], mut numpart: Int32) raises QhullFailure -> Ref[Facet]:
    """qh_findbest: the best facet for point, by a directed search from startfacet."""
    var bestdist = -REALmax / 2
    var bestfacet = Ref[Facet]()
    var lastfacet = Ref[Facet]()
    var oldtrace = qh[].IStracing
    var visitid = next_visit_id(qh)
    var numpartnew = Int32(0)
    var testhorizon = True
    var minoutside = qh[].MINoutside
    zinc_(qh, Zfindbest)
    if qh[].IStracing >= 4 or (qh[].TRACElevel != 0 and qh[].TRACEpoint >= 0
                                      and Int64(qh[].TRACEpoint) == pointid(qh, point)):
        if qh[].TRACElevel > qh[].IStracing:
            qh[].IStracing = qh[].TRACElevel
        fprintf(qh, 8004, ferr(qh).address, cformat("qh_findbest: point p%d starting at f%d isnewfacets? %d, unless %d exit if > %2.2g,"), Int32(pointid(qh, point)), Int32(facet_id(startfacet)), Int32(isnewfacets), Int32(bestoutside), Float64(minoutside))
        fprintf(qh, 8005, ferr(qh).address, cformat(" testhorizon? %d, noupper? %d,"), Int32(1), Int32(noupper))
        fprintf(qh, 8006, ferr(qh).address, cformat(" Last qh_addpoint p%d,"), Int32(furthest_id(qh)))
        fprintf(qh, 8007, ferr(qh).address, cformat(" Last merge #%d, max_outside %2.2g\n"), Int32(zval_(qh, Ztotmerge)), Float64(qh[].max_outside))
    if isoutside:
        isoutside.value()[] = True
    var returned = False  # goto LABELreturn_best
    if not startfacet[].has(Facet.FLIPPED):
        numpart = 1
        distplane(qh, point, startfacet, dist)
        if (not bestoutside and dist >= minoutside
                and (not startfacet[].has(Facet.UPPERDELAUNAY) or not noupper)):
            bestfacet = startfacet
            returned = True
        else:
            bestdist = dist
            if not startfacet[].has(Facet.UPPERDELAUNAY):
                bestfacet = startfacet
    else:
        numpart = 0
    if not returned:
        startfacet[].visitid = visitid
        var facet = startfacet
        while facet:
            if qh[].IStracing >= 4:
                fprintf(qh, 4001, ferr(qh).address, cformat("qh_findbest: neighbors of f%d, bestdist %2.2g f%d\n"), Int32(facet_id(facet)), Float64(bestdist), Int32(getid_(bestfacet)))
            lastfacet = facet
            var nearer = Ref[Facet]()
            for neighbor in facet[].neighbors:
                if not neighbor[].has(Facet.NEWFACET) and isnewfacets:
                    continue
                if neighbor[].visitid == visitid:
                    continue
                neighbor[].visitid = visitid
                if not neighbor[].has(Facet.FLIPPED):
                    numpart = numpart + 1
                    distplane(qh, point, neighbor, dist)
                    var d = dist
                    if d > bestdist:
                        if (not bestoutside and d >= minoutside
                                and (not neighbor[].has(Facet.UPPERDELAUNAY) or not noupper)):
                            bestfacet = neighbor
                            returned = True
                            break
                        if not neighbor[].has(Facet.UPPERDELAUNAY):
                            bestfacet = neighbor
                            bestdist = d
                            nearer = neighbor
                            break
                        elif not bestfacet:
                            bestdist = d
                            nearer = neighbor
                            break
            if returned:
                break
            facet = nearer
    if not returned:
        var best = bestdist
        if isnewfacets:
            if not bestfacet:
                best = -REALmax / 2
                bestfacet = findbestnew(qh, point, qh[].newfacet_list, best, bestoutside,
                                        isoutside, numpartnew)
                testhorizon = False
            elif not qh[].findbest_notsharp and best < -qh[].DISTround:
                if sharpnewfacets(qh):
                    zinc_(qh, Zfindnewsharp)
                    bestfacet = findbestnew(qh, point, bestfacet, best, bestoutside, isoutside,
                                            numpartnew)
                    testhorizon = False
                    qh[].findbestnew = True
                else:
                    qh[].findbest_notsharp = True
        if not bestfacet:
            bestfacet = findbestlower(qh, lastfacet, point, best, numpart)
        if testhorizon:
            bestfacet = findbesthorizon(qh, False, point, bestfacet, noupper, best, numpartnew)
        dist = best
        if Bool(isoutside) and best < minoutside:
            isoutside.value()[] = False
    zadd_(qh, Zfindbesttot, numpart)
    zmax_(qh, Zfindbestmax, numpart)
    numpart = numpart + numpartnew
    qh[].IStracing = oldtrace
    return bestfacet


def findbesthorizon(qh: Ref[QhT], ischeckmax: Bool, point: Ref[Float64], startfacet: Ref[Facet], noupper: Bool,
                    mut bestdist: Float64, mut numpart: Int32) raises QhullFailure -> Ref[Facet]:
    """qh_findbesthorizon: the best facet among the horizon (and coplanar) facets of startfacet."""
    var bestfacet = startfacet
    var best_value = bestdist
    var nextfacet = Ref[Facet]()
    var numpartinit = numpart
    var numpart_current = numpartinit
    var dim = Int(qh[].hull_dim)
    var fast = not qh[].RANDOMdist and qh[].IStracing < 4
    var numcoplanar = Int32(0)
    var numfacet = Int32(0)
    var visitid = next_visit_id(qh)
    var newbest = False
    if not ischeckmax:
        zinc_(qh, Zfindhorizon)
    else:
        if (not qh[].ONLYgood or startfacet[].has(Facet.GOOD)) \
                and best_value > startfacet[].maxoutside:
            startfacet[].maxoutside = best_value
    var searchdist = search_dist(qh)
    var minsearch = best_value - searchdist
    if ischeckmax:
        if minsearch > -searchdist:
            minsearch = -searchdist
    var coplanarfacetset_size = Int32(0)
    startfacet[].visitid = visitid
    var facet = startfacet
    var minoutside = qh[].MINoutside
    while True:
        numfacet += 1
        var is_5x_minsearch = (ischeckmax and facet[].nummerge() > 10
                               and set_size(qh, facet[].neighbors) > 100)
        if qh[].IStracing >= 4:
            fprintf(qh, 4002, ferr(qh).address, cformat("qh_findbesthorizon: test neighbors of f%d bestdist %2.2g f%d ischeckmax? %d noupper? %d "
                      "minsearch %2.2g is_5x? %d searchdist %2.2g\n"), Int32(facet_id(facet)), Float64(bestdist), Int32(getid_(bestfacet)), Int32(ischeckmax), Int32(noupper), Float64(minsearch), Int32(1 if is_5x_minsearch else 0), Float64(searchdist))
        var neighbors = facet[].neighbors
        if neighbors:
            for neighbor in neighbors:
                if neighbor[].visitid == visitid:
                    continue
                neighbor[].visitid = visitid
                if not neighbor[].has(Facet.FLIPPED):
                    var d: Float64
                    if fast:
                        d = plane_distance(dim, point, neighbor)
                        zinc_(qh, Zdistplane)
                        numpart_current += 1
                    else:
                        d = distplane_value(qh, point, neighbor)
                        numpart_current = numpart + 1
                        best_value = bestdist
                    numpart = numpart_current
                    if d > best_value:
                        if (not neighbor[].has(Facet.UPPERDELAUNAY) or ischeckmax
                                or (not noupper and d >= minoutside)):
                            if not ischeckmax:
                                minsearch = d - searchdist
                                if d > best_value + searchdist:
                                    zinc_(qh, Zfindjump)
                                    coplanarfacetset_size = 0
                            bestfacet = neighbor
                            best_value = d
                            bestdist = d
                            newbest = True
                    elif is_5x_minsearch:
                        if d < 5.0 * minsearch:
                            continue
                    elif d < minsearch:
                        continue
                    if ischeckmax and d > neighbor[].maxoutside:
                        neighbor[].maxoutside = d
                if nextfacet:
                    numcoplanar += 1
                    var coplanarset = qh[].coplanarfacetset
                    if not coplanarfacetset_size:
                        coplanarset[0] = nextfacet
                        coplanarset.truncate(1)
                    else:
                        set_append(qh, qh[].coplanarfacetset, nextfacet)
                    coplanarfacetset_size += 1
                nextfacet = neighbor
        facet = nextfacet
        if facet:
            nextfacet = None
        elif not coplanarfacetset_size:
            break
        else:
            coplanarfacetset_size -= 1
            if not coplanarfacetset_size:
                var coplanarset = qh[].coplanarfacetset
                facet = coplanarset[0]
                coplanarset.truncate(0)
            else:
                facet = set_dellast(qh[].coplanarfacetset)
    if not ischeckmax:
        zadd_(qh, Zfindhorizontot, numpart - numpartinit)
        zmax_(qh, Zfindhorizonmax, numpart - numpartinit)
        if newbest:
            zinc_(qh, Znewbesthorizon)
    if qh[].IStracing >= 4:
        fprintf(qh, 4003, ferr(qh).address, cformat("qh_findbesthorizon: p%d, newbest? %d, bestfacet f%d, bestdist %2.2g, numfacet %d, "
                  "coplanarfacets %d, numdist %d\n"), Int32(pointid(qh, point)), Int32(1 if newbest else 0), Int32(getid_(bestfacet)), Float64(bestdist), Int32(numfacet), Int32(numcoplanar), Int32(numpart - numpartinit))
    return bestfacet


def scan_new_facets[fixed_dim: Int](qh: Ref[QhT], point: Ref[Float64], startfacet: Ref[Facet],
                                    visitid: UInt32, minoutside: Float64, distoutside: Float64,
                                    isdistoutside: Bool) -> Tuple[Ref[Facet], Float64, Float64, Int32, Bool]:
    """Untraced, unperturbed distance search. Keep the point and counters local."""
    var bestdist = -REALmax / 2
    var bestfacet: Ref[Facet] = None
    var lastdist = 0.0
    var count: Int32 = 0
    var facet = startfacet
    var dim = Int(qh[].hull_dim)
    for pass_index in range(2):
        while facet and facet[].next:
            if facet == startfacet and pass_index != 0:
                break
            facet[].visitid = visitid
            if not facet[].has(Facet.FLIPPED):
                var d: Float64
                comptime if fixed_dim:
                    d = plane_distance_fixed[fixed_dim](point, facet[].normal, facet[].offset)
                else:
                    d = plane_distance(dim, point, facet)
                count += 1
                lastdist = d
                if d > bestdist and (not facet[].has(Facet.UPPERDELAUNAY) or d >= minoutside):
                    bestfacet = facet
                    if isdistoutside and d >= distoutside:
                        return (bestfacet, bestdist, lastdist, count, True)
                    bestdist = d
            facet = facet[].next
        facet = qh[].newfacet_list
    return (bestfacet, bestdist, lastdist, count, False)


def scan_new_facets_dispatch(qh: Ref[QhT], point: Ref[Float64], startfacet: Ref[Facet], visitid: UInt32,
                             minoutside: Float64, distoutside: Float64,
                             isdistoutside: Bool) -> Tuple[Ref[Facet], Float64, Float64, Int32, Bool]:
    var dim = Int(qh[].hull_dim)
    comptime for k in range(2, 5):
        if dim == k:
            return scan_new_facets[k](qh, point, startfacet, visitid, minoutside, distoutside, isdistoutside)
    return scan_new_facets[0](qh, point, startfacet, visitid, minoutside, distoutside, isdistoutside)


def findbestnew(qh: Ref[QhT], point: Ref[Float64], startfacet: Ref[Facet], mut dist: Float64, bestoutside: Bool,
                isoutside: Maybe[CBool], mut numpart: Int32) raises QhullFailure -> Ref[Facet]:
    """qh_findbestnew: the best new facet for point (all new facets, then their horizon)."""
    var bestdist = -REALmax / 2
    var bestfacet = Ref[Facet]()
    var oldtrace = qh[].IStracing
    var visitid = next_visit_id(qh)
    var distoutside = 0.0
    var isdistoutside: Bool
    if not startfacet or not startfacet[].next:
        if qh[].MERGING:
            fprintf(qh, 6001, ferr(qh).address, cformat("qhull topology error (qh_findbestnew): merging has formed and deleted a "
                    "cone of new facets.  Can not continue.\n"))
            errexit(qh, qh_ERRtopology)
        else:
            fprintf(qh, 6002, ferr(qh).address, cformat("qhull internal error (qh_findbestnew): no new facets for point p%d\n"), Int32(furthest_id(qh)))
            errexit(qh, qh_ERRqhull)
    zinc_(qh, Zfindnew)
    if qh[].BESToutside or bestoutside:
        isdistoutside = False
    else:
        isdistoutside = True
        distoutside = dist_outside(qh)
    if isoutside:
        isoutside.value()[] = True
    numpart = 0
    if qh[].IStracing >= 4 or (qh[].TRACElevel != 0 and qh[].TRACEpoint >= 0
                                      and Int64(qh[].TRACEpoint) == pointid(qh, point)):
        if qh[].TRACElevel > qh[].IStracing:
            qh[].IStracing = qh[].TRACElevel
        fprintf(qh, 8008, ferr(qh).address, cformat("qh_findbestnew: point p%d facet f%d. Stop? %d if dist > %2.2g,"), Int32(pointid(qh, point)), Int32(facet_id(startfacet)), Int32(1 if isdistoutside else 0), Float64(distoutside))
        fprintf(qh, 8009, ferr(qh).address, cformat(" Last qh_addpoint p%d, qh.visit_id %d, vertex_visit %d,"), Int32(furthest_id(qh)), Int32(visitid), Int32(qh[].vertex_visit))
        fprintf(qh, 8010, ferr(qh).address, cformat(" Last merge #%d\n"), Int32(zval_(qh, Ztotmerge)))
    var returned = False  # goto LABELreturn_bestnew
    var minoutside = qh[].MINoutside
    if not qh[].RANDOMdist and qh[].IStracing < 4:
        var scanned = scan_new_facets_dispatch(qh, point, startfacet, visitid, minoutside, distoutside, isdistoutside)
        bestfacet = scanned[0]
        bestdist = scanned[1]
        var count = scanned[3]
        returned = scanned[4]
        if count:
            dist = scanned[2]
            numpart = count
            zadd_(qh, Zdistplane, count)
    else:
        var facet = startfacet
        for i in range(2):
            if facet:
                while facet and facet[].next:
                    if facet == startfacet and i != 0:
                        break
                    facet[].visitid = visitid
                    if not facet[].has(Facet.FLIPPED):
                        distplane(qh, point, facet, dist)
                        numpart = numpart + 1
                        var d = dist
                        if d > bestdist:
                            if not facet[].has(Facet.UPPERDELAUNAY) or d >= minoutside:
                                bestfacet = facet
                                if isdistoutside and d >= distoutside:
                                    returned = True
                                    break
                                bestdist = d
                    facet = facet[].next
            if returned:
                break
            facet = qh[].newfacet_list
    if not returned:
        var best = bestdist
        bestfacet = findbesthorizon(qh, False, point, bestfacet if bestfacet else startfacet, False, best,
                                    numpart)
        dist = best
        if Bool(isoutside) and dist < minoutside:
            isoutside.value()[] = False
    zadd_(qh, Zfindnewtot, numpart)
    zmax_(qh, Zfindnewmax, numpart)
    if qh[].IStracing >= 4:
        fprintf(qh, 4004, ferr(qh).address, cformat("qh_findbestnew: bestfacet f%d bestdist %2.2g for p%d f%d bestoutside? %d \n"), Int32(getid_(bestfacet)), Float64(dist), Int32(pointid(qh, point)), Int32(facet_id(startfacet)), Int32(bestoutside))
    qh[].IStracing = oldtrace
    return bestfacet


# --- hyperplanes ---

def backnormal(qh: Ref[QhT], rows: Ref[Ref[Float64]], numrow: Int32, numcol: Int32, sign: Bool, normal: Ref[Float64],
               mut nearzero: CBool) raises QhullFailure:
    """qh_backnormal: the normal of an upper-triangular matrix by back substitution."""
    var zerocol = Int32(-1)
    var signval = -1.0 if sign else 1.0
    var np = Int(numcol) - 1
    normal[np] = signval
    np -= 1
    var mindenom_2 = qh[].MINdenom_2
    var i = Int(numrow)
    while i > 0:
        i -= 1
        normal[np] = 0.0
        var ai = rows[i] + i + 1
        var ak = np + 1
        for _ in range(i + 1, Int(numcol)):
            normal[np] = normal[np] - ai[] * normal[ak]
            ai += 1
            ak += 1
        var diagonal = rows[i][i]
        if fabs_(diagonal) > mindenom_2:
            normal[np] = guarded_div(normal[np], diagonal)
            np -= 1
        else:
            var waszero = CBool(False)
            normal[np] = divzero(normal[np], diagonal, qh[].MINdenom_1_2,
                                          waszero)
            if waszero:
                zerocol = Int32(i)
                normal[np] = signval
                np -= 1
                for t in range(np + 2, Int(numcol)):
                    normal[t] = 0.0
            else:
                np -= 1
    if zerocol != -1:
        nearzero = True
        if qh[].IStracing >= 4:
            fprintf(qh, 4005, ferr(qh).address, cformat("qh_backnormal: zero diagonal at column %d.\n"), Int32(-1))
        zinc_(qh, Zback0)
        joggle_restart(qh, "zero diagonal on back substitution")


@inline(.always)
def eliminate_columns(ai: Ref[Float64], ak: Ref[Float64], count: Int, factor: Float64):
    """Independent column updates; retain the scalar order for overlapping rows."""
    comptime width = simd_width_of[DType.float64]()
    var i = 0
    if count >= width and (not ai + count > ak or not ak + count > ai):
        var target = Pointer[Float64, MutUntrackedOrigin](unsafe_from_address=Int(ai.address))
        var source = Pointer[Float64, MutUntrackedOrigin](unsafe_from_address=Int(ak.address))
        var factors = SIMD[DType.float64, width](factor)
        while i + width <= count:
            var a = target.unsafe_load[width=width, alignment=8](i)
            var b = source.unsafe_load[width=width, alignment=8](i)
            target.unsafe_store[alignment=8](i, a - factors * b)
            i += width
    for j in range(i, count):
        var address = ai + j
        address[] = address[] - factor * ak[j]


def gausselim(qh: Ref[QhT], rows: Ref[Ref[Float64]], numrow: Int32, numcol: Int32, mut sign: CBool,
              mut nearzero: CBool) raises QhullFailure:
    var pivot_abs = 0.0
    var nearzero_table = qh[].NEARzero
    nearzero = False
    for k in range(Int(numrow)):
        pivot_abs = fabs_(rows[k][k])
        var pivoti = k
        for i in range(k + 1, Int(numrow)):
            var temp = fabs_(rows[i][k])
            if temp > pivot_abs:
                pivot_abs = temp
                pivoti = i
        if pivoti != k:
            var rowp = rows[pivoti]
            rows[pivoti] = rows[k]
            rows[k] = rowp
            sign = not sign
        if pivot_abs <= nearzero_table[k]:
            nearzero = True
            if pivot_abs == 0.0:
                if qh[].IStracing >= 4:
                    fprintf(qh, 8011, ferr(qh).address, cformat("qh_gausselim: 0 pivot at column %d. (%2.2g < %2.2g)\n"), Int32(k), Float64(pivot_abs), Float64(qh[].DISTround))
                    printmatrix(qh, ferr(qh), cstr("Matrix:"), rows, numrow, numcol)
                zinc_(qh, Zgauss0)
                joggle_restart(qh, "zero pivot for Gaussian elimination")
                continue
        var pivotrow = rows[k] + k
        var pivot = pivotrow[]
        pivotrow += 1
        for i in range(k + 1, Int(numrow)):
            var ai = rows[i] + k
            var n = ai[] / pivot
            ai += 1
            eliminate_columns(ai, pivotrow, Int(numcol) - (k + 1), n)
    wmin_(qh, Wmindenom, pivot_abs)
    if qh[].IStracing >= 5:
        printmatrix(qh, ferr(qh), cstr("qh_gausselem: result"), rows, numrow, numcol)


def getangle(qh: Ref[QhT], vect1: Ref[Float64], vect2: Ref[Float64]) raises QhullFailure -> Float64:
    """qh_getangle: the dot product of two hull_dim vectors."""
    var angle = 0.0
    for k in range(Int(qh[].hull_dim)):
        angle += vect1[k] * vect2[k]
    if qh[].RANDOMdist:
        var randr = random_int(qh)
        angle += (2.0 * randr / RANDOM_MAX - 1.0) * qh[].RANDOMfactor
    if qh[].IStracing >= 4:
        fprintf(qh, 4006, ferr(qh).address, cformat("qh_getangle: %4.4g\n"), Float64(angle))
    return angle


def getcenter(qh: Ref[QhT], vertices: Set[Vertex]) raises QhullFailure -> Ref[Float64]:
    """qh_getcenter: the arithmetic center of a set of vertices (qh_memalloc'd)."""
    var count = set_size(qh, vertices)
    if count < 2:
        fprintf(qh, 6003, ferr(qh).address, cformat("qhull internal error (qh_getcenter): not defined for %d points\n"), Int32(count))
        errexit(qh, qh_ERRqhull)
    var center = mem_alloc[Float64](qh, qh[].normal_size)
    for k in range(Int(qh[].hull_dim)):
        var c = 0.0
        if vertices:
            for vertex in vertices:
                c += vertex[].point[k]
        center[k] = c / Float64(count)
    return center


def getcentrum(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure -> Ref[Float64]:
    """qh_getcentrum: the center of facet's vertices projected onto its hyperplane."""
    var dist: Float64
    var point = getcenter(qh, facet[].vertices)
    zinc_(qh, Zcentrumtests)
    dist = distplane_value(qh, point, facet)
    var centrum = projectpoint(qh, point, facet, dist)
    mem_free(qh, point, qh[].normal_size)
    if qh[].IStracing >= 4:
        fprintf(qh, 4007, ferr(qh).address, cformat("qh_getcentrum: for f%d, %d vertices dist= %2.2g\n"), Int32(facet_id(facet)), Int32(set_size(qh, facet[].vertices)), Float64(dist))
    return centrum


def getdistance(qh: Ref[QhT], facet: Ref[Facet], neighbor: Ref[Facet], mut mindist: Float64, mut maxdist: Float64) raises QhullFailure -> Float64:
    """qh_getdistance: the min and max distance of facet's vertices (not in neighbor) to neighbor."""
    var dist: Float64
    var facet_vertices = facet[].vertices
    var neighbor_vertices = neighbor[].vertices
    for vertex in facet_vertices:
        vertex[].put(Vertex.SEEN, False)
    for vertex in neighbor_vertices:
        vertex[].put(Vertex.SEEN, True)
    var mind = 0.0
    var maxd = 0.0
    if facet_vertices:
        for vertex in facet_vertices:
            if not vertex[].has(Vertex.SEEN):
                zinc_(qh, Zbestdist)
                dist = distplane_value(qh, vertex[].point, neighbor)
                if dist < mind:
                    mind = dist
                elif dist > maxd:
                    maxd = dist
    mindist = mind
    maxdist = maxd
    mind = -mind
    if maxd > mind:
        return maxd
    return mind


def normalize2(qh: Ref[QhT], normal: Ref[Float64], dim: Int32, toporient: Bool, minnorm: Ref[Float64], ismin: Ref[CBool]) raises QhullFailure:
    """qh_normalize2: normalizes normal (negated unless toporient); sets *ismin if norm < *minnorm."""
    var norm = 0.0
    if dim == 2:
        var n0 = normal[0]
        var n1 = normal[1]
        norm = sqrt(n0 * n0 + n1 * n1)
    elif dim == 3:
        var n0 = normal[0]
        var n1 = normal[1]
        var n2 = normal[2]
        norm = sqrt(n0 * n0 + n1 * n1 + n2 * n2)
    elif dim == 4:
        var n0 = normal[0]
        var n1 = normal[1]
        var n2 = normal[2]
        var n3 = normal[3]
        norm = sqrt(n0 * n0 + n1 * n1 + n2 * n2 + n3 * n3)
    elif dim > 4:
        var n0 = normal[0]
        var n1 = normal[1]
        var n2 = normal[2]
        var n3 = normal[3]
        norm = n0 * n0 + n1 * n1 + n2 * n2 + n3 * n3
        for k in range(4, Int(dim)):
            norm += normal[k] * normal[k]
        norm = sqrt(norm)
    if minnorm:
        ismin[] = True if norm < minnorm[] else False
    wmin_(qh, Wmindenom, norm)
    if norm > qh[].MINdenom:
        if not toporient:
            norm = -norm
        normal[0] = normal[0] / norm
        normal[1] = normal[1] / norm
        for k in range(2, Int(dim)):
            normal[k] = normal[k] / norm
    elif norm == 0.0:
        var temp = sqrt(1.0 / Float64(dim))
        for k in range(Int(dim)):
            normal[k] = temp
    else:
        if not toporient:
            norm = -norm
        var mindenom_1 = qh[].MINdenom_1
        for k in range(Int(dim)):
            var zerodiv = CBool(False)
            var temp = divzero(normal[k], norm, mindenom_1, zerodiv)
            if not zerodiv:
                normal[k] = temp
            else:
                var maxp = maxabsval(normal, dim)
                var unit = 1.0 if maxp[] * norm >= 0.0 else -1.0
                for j in range(Int(dim)):
                    normal[j] = 0.0
                maxp[] = unit
                zinc_(qh, Znearlysingular)
                if qh[].IStracing:
                    fprintf(qh, 1, ferr(qh).address, cformat("qh_normalize: norm=%2.2g too small during p%d\n"), Float64(norm), Int32(furthest_id(qh)))
                return


def projectpoint(qh: Ref[QhT], point: Ref[Float64], facet: Ref[Facet], dist: Float64) raises QhullFailure -> Ref[Float64]:
    """qh_projectpoint: point projected onto facet's hyperplane (qh_memalloc'd)."""
    var newpoint = mem_alloc_quick[Float64](qh, qh[].normal_size)
    var normal = facet[].normal
    for k in range(Int(qh[].hull_dim)):
        newpoint[k] = point[k] - dist * normal[k]
    return newpoint


@inline(.always)
def det2_(a1: Float64, a2: Float64, b1: Float64, b2: Float64) -> Float64:
    return a1 * b2 - a2 * b1


@inline(.always)
def det3_(a1: Float64, a2: Float64, a3: Float64, b1: Float64, b2: Float64, b3: Float64, c1: Float64, c2: Float64,
          c3: Float64) -> Float64:
    return a1 * det2_(b2, b3, c2, c3) - b1 * det2_(a2, a3, c2, c3) + c1 * det2_(a2, a3, b2, b3)


@inline(.always)
def d_(rows: Ref[Ref[Float64]], p1: Int, p2: Int, axis: Int) -> Float64:
    """dX, dY, dZ, dW (axis 0..3): rows[p1][axis] - rows[p2][axis]."""
    return rows[p1][axis] - rows[p2][axis]


def checkflipped(qh: Ref[QhT], facet: Ref[Facet], distp: Maybe[Float64], allerror: Bool) raises QhullFailure -> Bool:
    """qh_checkflipped (poly_r.c): False (and sets f.flipped) if qh.interior_point is above the facet."""
    if facet[].has(Facet.FLIPPED) and not distp:
        return False
    var dist: Float64
    zinc_(qh, Zdistcheck)
    dist = distplane_value(qh, qh[].interior_point, facet)
    if distp:
        distp.value()[] = dist
    if (allerror and dist >= -qh[].DISTround) or (not allerror and dist > 0.0):
        facet[].put(Facet.FLIPPED, True)
        if qh[].IStracing != 0:  # trace0
            fprintf(qh, 19, ferr(qh).address, cformat("qh_checkflipped: facet f%d flipped, allerror? %d, distance= %6.12g during p%d\n"), Int32(facet_id(facet)), Int32(allerror), Float64(dist), Int32(furthest_id(qh)))
        if qh[].num_facets > qh[].hull_dim + 1:
            zinc_(qh, Zflippedfacets)
            joggle_restart(qh, "flipped facet")
        return False
    return True


def setfacetplane(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure:
    """qh_setfacetplane: facet's normal and offset from its vertices."""
    var normsize = qh[].normal_size
    var oldtrace = Int32(0)
    var dist: Float64 = 0
    var vertices = facet[].vertices
    var point0 = vertices[0][].point
    var nearzero = CBool(False)
    var dim = Int(qh[].hull_dim)
    zinc_(qh, Zsetplane)
    if not facet[].normal:
        facet[].normal = mem_alloc_quick[Float64](qh, normsize)
    if facet == qh[].tracefacet:
        oldtrace = qh[].IStracing
        qh[].IStracing = 5
        fprintf(qh, 8012, ferr(qh).address, cformat("qh_setfacetplane: facet f%d created.\n"), Int32(facet_id(facet)))
        fprintf(qh, 8013, ferr(qh).address, cformat("  Last point added to hull was p%d."), Int32(furthest_id(qh)))
        if zval_(qh, Ztotmerge):
            fprintf(qh, 8014, ferr(qh).address, cformat("  Last merge was #%d."), Int32(zval_(qh, Ztotmerge)))
        fprintf(qh, 8015, ferr(qh).address, cformat("\n\nCurrent summary is:\n"))
        printsummary(qh, ferr(qh))
    var gm_row = qh[].gm_row
    var toporient = UInt32(1) if facet[].has(Facet.TOPORIENT) else UInt32(0)
    var offset = Ref(to=facet[].offset)
    if dim <= 4:
        var i = 0
        if qh[].RANDOMdist:
            var gmcoord = qh[].gm_matrix
            for vertex in vertices:
                gm_row[Int(i)] = gmcoord
                i += 1
                var c = vertex[].point
                for _ in range(dim):
                    gmcoord[] = c[]
                                   * randomfactor(qh, qh[].RANDOMa, qh[].RANDOMb)
                    gmcoord += 1
                    c += 1
        else:
            for vertex in vertices:
                gm_row[Int(i)] = vertex[].point
                i += 1
        sethyperplane_det(qh, Int32(dim), gm_row, point0, toporient != 0, facet[].normal,
                          offset[], nearzero)
    if dim > 4 or nearzero:
        var i = 0
        var gmcoord = qh[].gm_matrix
        for vertex in vertices:
            var vpoint = vertex[].point
            if vpoint != point0:
                gm_row[Int(i)] = gmcoord
                i += 1
                for k in range(dim):
                    gmcoord[] = vpoint[k] - point0[k]
                    gmcoord += 1
        gm_row[Int(i)] = gmcoord
        if qh[].RANDOMdist:
            gmcoord = qh[].gm_matrix
            for _ in range(dim - 1):
                for _ in range(dim):
                    gmcoord[] = gmcoord[]
                                   * randomfactor(qh, qh[].RANDOMa, qh[].RANDOMb)
                    gmcoord += 1
        sethyperplane_gauss(qh, Int32(dim), gm_row, point0, toporient != 0, facet[].normal,
                            offset[], nearzero)
        if nearzero:
            if orientoutside(qh, facet):
                if qh[].IStracing:
                    fprintf(qh, 2, ferr(qh).address, cformat("qh_setfacetplane: flipped orientation due to nearzero gauss and "
                            "interior_point test.  During p%d\n"), Int32(furthest_id(qh)))
    facet[].put(Facet.UPPERDELAUNAY, False)
    if qh[].DELAUNAY:
        var last = facet[].normal[dim - 1]
        if qh[].UPPERdelaunay:
            if last >= qh[].ANGLEround * ZERO_DELAUNAY:
                facet[].put(Facet.UPPERDELAUNAY, True)
        else:
            if last > -qh[].ANGLEround * ZERO_DELAUNAY:
                facet[].put(Facet.UPPERDELAUNAY, True)
    if (qh[].PRINTstatistics or qh[].IStracing != 0 or qh[].TRACElevel != 0
            or qh[].JOGGLEmax < REALmax):
        qh[].old_randomdist = qh[].RANDOMdist
        qh[].RANDOMdist = False
        for vertex in vertices:
            if vertex[].point != point0:
                var istrace = False
                zinc_(qh, Zdiststat)
                dist = distplane_value(qh, vertex[].point, facet)
                var d = fabs_(dist)
                zinc_(qh, Znewvertex)
                wadd_(qh, Wnewvertex, d)
                if d > wval_(qh, Wnewvertexmax):
                    wval_(qh, Wnewvertexmax) = d
                    if d > qh[].max_outside:
                        qh[].max_outside = d
                        if d > qh[].TRACEdist:
                            istrace = True
                elif -d > qh[].TRACEdist:
                    istrace = True
                if istrace:
                    fprintf(qh, 3060, ferr(qh).address, cformat("qh_setfacetplane: ====== vertex p%d(v%d) increases max_outside "
                              "to %2.2g for new facet f%d last p%d\n"), Int32(pointid(qh, vertex[].point)), Int32(vertex[].id), Float64(d), Int32(facet_id(facet)), Int32(furthest_id(qh)))
                    errprint(qh, cstr("DISTANT"), facet, None, None, None)
        qh[].RANDOMdist = qh[].old_randomdist
    if qh[].IStracing >= 4:
        fprintf(qh, 8017, ferr(qh).address, cformat("qh_setfacetplane: f%d offset %2.2g normal: "), Int32(facet_id(facet)), Float64(facet[].offset))
        for k in range(dim):
            fprintf(qh, 8018, ferr(qh).address, cformat("%2.2g "), Float64(facet[].normal[k]))
        fprintf(qh, 8019, ferr(qh).address, cformat("\n"))
    _ = checkflipped(qh, facet, None, True)
    if facet == qh[].tracefacet:
        qh[].IStracing = oldtrace
        printfacet(qh, ferr(qh), facet)


def sethyperplane_det(qh: Ref[QhT], dim: Int32, rows: Ref[Ref[Float64]], point0: Ref[Float64], toporient: Bool, normal: Ref[Float64],
                      mut offset: Float64, mut nearzero: CBool) raises QhullFailure:
    """qh_sethyperplane_det: the hyperplane through dim points by determinants (dim 2..4)."""
    if dim == 2:
        normal[0] = d_(rows, 1, 0, 1)
        normal[1] = d_(rows, 0, 1, 0)
        normalize2(qh, normal, dim, toporient, None, None)
        offset = -(point0[0] * normal[0] + point0[1] * normal[1])
        nearzero = False
    elif dim == 3:
        normal[0] = det2_(d_(rows, 2, 0, 1), d_(rows, 2, 0, 2), d_(rows, 1, 0, 1), d_(rows, 1, 0, 2))
        normal[1] = det2_(d_(rows, 1, 0, 0), d_(rows, 1, 0, 2), d_(rows, 2, 0, 0), d_(rows, 2, 0, 2))
        normal[2] = det2_(d_(rows, 2, 0, 0), d_(rows, 2, 0, 1), d_(rows, 1, 0, 0), d_(rows, 1, 0, 1))
        normalize2(qh, normal, dim, toporient, None, None)
        var off = -(point0[0] * normal[0] + point0[1] * normal[1]
                    + point0[2] * normal[2])
        offset = off
        var maxround = qh[].DISTround
        var i = Int(dim)
        while i > 0:
            i -= 1
            var point = rows[i]
            if point != point0:
                var dist = off + (point[0] * normal[0] + point[1] * normal[1]
                                  + point[2] * normal[2])
                if dist > maxround or dist < -maxround:
                    nearzero = True
                    break
    elif dim == 4:
        normal[0] = -det3_(d_(rows, 2, 0, 1), d_(rows, 2, 0, 2), d_(rows, 2, 0, 3),
                                    d_(rows, 1, 0, 1), d_(rows, 1, 0, 2), d_(rows, 1, 0, 3),
                                    d_(rows, 3, 0, 1), d_(rows, 3, 0, 2), d_(rows, 3, 0, 3))
        normal[1] = det3_(d_(rows, 2, 0, 0), d_(rows, 2, 0, 2), d_(rows, 2, 0, 3),
                                   d_(rows, 1, 0, 0), d_(rows, 1, 0, 2), d_(rows, 1, 0, 3),
                                   d_(rows, 3, 0, 0), d_(rows, 3, 0, 2), d_(rows, 3, 0, 3))
        normal[2] = -det3_(d_(rows, 2, 0, 0), d_(rows, 2, 0, 1), d_(rows, 2, 0, 3),
                                    d_(rows, 1, 0, 0), d_(rows, 1, 0, 1), d_(rows, 1, 0, 3),
                                    d_(rows, 3, 0, 0), d_(rows, 3, 0, 1), d_(rows, 3, 0, 3))
        normal[3] = det3_(d_(rows, 2, 0, 0), d_(rows, 2, 0, 1), d_(rows, 2, 0, 2),
                                   d_(rows, 1, 0, 0), d_(rows, 1, 0, 1), d_(rows, 1, 0, 2),
                                   d_(rows, 3, 0, 0), d_(rows, 3, 0, 1), d_(rows, 3, 0, 2))
        normalize2(qh, normal, dim, toporient, None, None)
        var off = -(point0[0] * normal[0] + point0[1] * normal[1]
                    + point0[2] * normal[2] + point0[3] * normal[3])
        offset = off
        var maxround = qh[].DISTround
        var i = Int(dim)
        while i > 0:
            i -= 1
            var point = rows[i]
            if point != point0:
                var dist = off + (point[0] * normal[0] + point[1] * normal[1]
                                  + point[2] * normal[2] + point[3] * normal[3])
                if dist > maxround or dist < -maxround:
                    nearzero = True
                    break
    if nearzero:
        zinc_(qh, Zminnorm)
        if qh[].IStracing:
            fprintf(qh, 3, ferr(qh).address, cformat("qh_sethyperplane_det: degenerate norm during p%d, use qh_sethyperplane_gauss "
                    "instead.\n"), Int32(furthest_id(qh)))


def sethyperplane_gauss(qh: Ref[QhT], dim: Int32, rows: Ref[Ref[Float64]], point0: Ref[Float64], toporient: Bool, normal: Ref[Float64],
                        mut offset: Float64, mut nearzero: CBool) raises QhullFailure:
    """qh_sethyperplane_gauss: the hyperplane through dim points by Gaussian elimination."""
    var sign = CBool(toporient)
    var nearzero2 = CBool(False)
    gausselim(qh, rows, dim - 1, dim, sign, nearzero)
    var k = Int(dim) - 1
    while k > 0:
        k -= 1
        if rows[k][k] < 0:
            sign = not sign
    if nearzero:
        zinc_(qh, Znearlysingular)
        if qh[].IStracing:
            fprintf(qh, 4, ferr(qh).address, cformat("qh_sethyperplane_gauss: nearly singular or axis parallel hyperplane during "
                    "p%d.\n"), Int32(furthest_id(qh)))
        backnormal(qh, rows, dim - 1, dim, Bool(sign), normal, nearzero2)
    else:
        backnormal(qh, rows, dim - 1, dim, Bool(sign), normal, nearzero2)
        if nearzero2:
            zinc_(qh, Znearlysingular)
            if qh[].IStracing:
                fprintf(qh, 5, ferr(qh).address, cformat("qh_sethyperplane_gauss: singular or axis parallel hyperplane at "
                        "normalization during p%d.\n"), Int32(furthest_id(qh)))
    if nearzero2:
        nearzero = True
    normalize2(qh, normal, dim, True, None, None)
    var off = -(point0[0] * normal[0])
    for j in range(1, Int(dim)):
        off -= point0[j] * normal[j]
    offset = off


# --- poly2_r.c routines used by qh_findbest (abi/poly2_r.mojo exports them) ---

def findbestlower(qh: Ref[QhT], upperfacet: Ref[Facet], point: Ref[Float64], mut bestdistp: Float64,
                  mut numpart: Int32) raises QhullFailure -> Ref[Facet]:
    """qh_findbestlower: best non-upperdelaunay, non-flipped neighbor of upperfacet (or of its nearest vertex)."""
    var bestfacet = Ref[Facet]()
    var bestdist = -REALmax / 2
    var dist = Float64(0)
    var isoutside = CBool(False)
    zinc_(qh, Zbestlower)
    var np = upperfacet[].neighbors.first()
    while np and np[]:
        var neighbor = np[]
        np += 1
        if neighbor[].has(Facet.UPPERDELAUNAY) or neighbor[].has(Facet.FLIPPED):
            continue
        numpart = numpart + 1
        dist = distplane_value(qh, point, neighbor)
        if dist > bestdist:
            bestfacet = neighbor
            bestdist = dist
    if not bestfacet:
        zinc_(qh, Zbestlowerv)
        var vertex = nearvertex(qh, upperfacet, point, dist)
        vertexneighbors(qh)
        for neighbor in vertex[].neighbors:
            if neighbor[].has(Facet.UPPERDELAUNAY) or neighbor[].has(Facet.FLIPPED):
                continue
            numpart = numpart + 1
            dist = distplane_value(qh, point, neighbor)
            if dist > bestdist:
                bestfacet = neighbor
                bestdist = dist
    if not bestfacet:
        zinc_(qh, Zbestlowerall)
        zmax_(qh, Zbestloweralln, qh[].num_facets)
        if qh[].IStracing >= 3:
            fprintf(qh, 3025, ferr(qh).address, cformat("qh_findbestlower: all neighbors of facet %d are flipped or upper Delaunay.  Search all facets\n"), Int32(facet_id(upperfacet)))
        var best = bestdist
        bestfacet = findfacet_all(qh, point, True, best, maybe(isoutside), numpart)
        bestdist = best
    bestdistp = bestdist
    if qh[].IStracing >= 3:
        fprintf(qh, 3015, ferr(qh).address, cformat("qh_findbestlower: f%d dist %2.2g for f%d p%d\n"), Int32(facet_id(bestfacet)), Float64(bestdist), Int32(facet_id(upperfacet)), Int32(pointid(qh, point)))
    return bestfacet


def findfacet_all(qh: Ref[QhT], point: Ref[Float64], noupper: Bool, mut bestdist: Float64, isoutside: Maybe[CBool],
                  mut numpart: Int32) raises QhullFailure -> Ref[Facet]:
    """qh_findfacet_all: exhaustive search for the first facet below point, else the nearest facet."""
    var bestfacet = Ref[Facet]()
    var dist: Float64 = 0
    var totpart: Int32 = 0
    bestdist = -REALmax
    if isoutside:
        isoutside.value()[] = False
    var facet = qh[].facet_list
    while facet and facet[].next:
        if facet[].has(Facet.FLIPPED) or not facet[].normal or facet[].has(Facet.VISIBLE):
            facet = facet[].next
            continue
        if noupper and facet[].has(Facet.UPPERDELAUNAY):
            facet = facet[].next
            continue
        totpart += 1
        dist = distplane_value(qh, point, facet)
        if dist > bestdist:
            bestdist = dist
            bestfacet = facet
            if dist > qh[].MINoutside:
                if isoutside:
                    isoutside.value()[] = True
                break
        facet = facet[].next
    numpart = totpart
    if qh[].IStracing >= 3:
        fprintf(qh, 3016, ferr(qh).address, cformat("qh_findfacet_all: p%d, noupper? %d, f%d, dist %2.2g, isoutside %d, totpart %d\n"), Int32(pointid(qh, point)), Int32(noupper), Int32(getid_(bestfacet)), Float64(bestdist), Int32(isoutside.value()[].value if isoutside else 0), Int32(totpart))
    return bestfacet


def nearvertex(qh: Ref[QhT], facet: Ref[Facet], point: Ref[Float64], mut bestdistp: Float64) raises QhullFailure -> Ref[Vertex]:
    """qh_nearvertex: the vertex of facet (or of its tricoplanar siblings) nearest to point."""
    var bestdist = REALmax
    var bestvertex = Ref[Vertex]()
    var dim = qh[].hull_dim
    if qh[].DELAUNAY:
        dim -= 1
    var vertices: Set[Vertex]
    if facet[].has(Facet.TRICOPLANAR):
        if not qh[].VERTEXneighbors or not facet[].center:
            fprintf(qh, 6158, ferr(qh).address, cformat("qhull internal error (qh_nearvertex): qh.VERTEXneighbors and facet->center required for tricoplanar facets\n"))
            errexit(qh, qh_ERRqhull, facet, None)
        vertices = set_temp[Vertex](qh, qh[].TEMPsize)
        var apex = facet[].vertices[0]
        var center = facet[].center
        for neighbor in apex[].neighbors:
            if neighbor[].center == center:
                for vertex in neighbor[].vertices:
                    set_append(qh, vertices, vertex)
    else:
        vertices = facet[].vertices
    for vertex in vertices:
        var dist = pointdist(vertex[].point, point, -dim)
        if dist < bestdist:
            bestdist = dist
            bestvertex = vertex
    if facet[].has(Facet.TRICOPLANAR):
        set_tempfree(qh, vertices)
    bestdistp = sqrt(bestdist)
    if not bestvertex:
        fprintf(qh, 6261, ferr(qh).address, cformat("qhull internal error (qh_nearvertex): did not find bestvertex for f%d p%d\n"), Int32(facet_id(facet)), Int32(pointid(qh, point)))
        errexit(qh, qh_ERRqhull, facet, None)
    if qh[].IStracing >= 3:
        fprintf(qh, 3019, ferr(qh).address, cformat("qh_nearvertex: v%d dist %2.2g for f%d p%d\n"), Int32(bestvertex[].id), Float64(bestdistp), Int32(facet_id(facet)), Int32(pointid(qh, point)))
    return bestvertex


def vertexneighbors(qh: Ref[QhT]) raises QhullFailure:
    """qh_vertexneighbors: the neighboring facets of each vertex (nop if qh.VERTEXneighbors)."""
    if qh[].VERTEXneighbors:
        return
    if qh[].IStracing >= 1:
        fprintf(qh, 1035, ferr(qh).address, cformat("qh_vertexneighbors: determining neighboring facets for each vertex\n"))
    qh[].vertex_visit = qh[].vertex_visit + 1
    var facet = qh[].facet_list
    while facet and facet[].next:
        if facet[].has(Facet.VISIBLE):
            facet = facet[].next
            continue
        for vertex in facet[].vertices:
            if vertex[].visitid != qh[].vertex_visit:
                vertex[].visitid = qh[].vertex_visit
                vertex[].neighbors = set_new[Facet](qh, qh[].hull_dim)
            set_append(qh, vertex[].neighbors, facet)
        facet = facet[].next
    qh[].VERTEXneighbors = True

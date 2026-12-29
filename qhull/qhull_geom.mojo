# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Facet distances, hyperplanes, normalization and centers (geom_r.c)."""
from cstdio import cptr, cformat
from qhull_errors import QhullFailure
from std.collections import Array
from std.math import sqrt
from std.memory import Pointer
from std.sys.info import simd_width_of
from raw import load, store
from qhull import cstr, errexit, f64, fprintf, i32, ptr, set_f64, set_i32, set_ptr, set_u32, u32, \
    flag, set_flag, bits, out_ptr, out_at, out_addr, RealOut, IntOut, BoolOut, MaybeReal, MaybeBool, maybe_at
from qhull_layout import *
from qhull_libqhull import joggle_restart, printsummary
from qhull_geom2 import divzero, maxabsval, orientoutside, pointdist, printmatrix, sharpnewfacets
from qhull_mem import mem_alloc, mem_alloc_quick, mem_free
from qhull_random import random_int, randomfactor, RANDOM_MAX
from qhull_set import elem, elem_addr, maxsize, set_append, set_dellast, set_index, set_new, set_size, set_temp, \
    set_tempfree
from qhull_user import errprint
from qhull_stat import zval_, wval_, set_wval, zinc_, zadd_, zmax_, wadd_, wmin_
from qhull_io import printfacet

comptime REAL_1 = "%6.16g "  # qh_REAL_1 (REALfloat 0)
comptime ZERO_DELAUNAY: Float64 = 2.0  # qh_ZEROdelaunay


# --- fields and macros ---

@inline(.always)
def first_(set: UInt64) -> UInt64:
    """The address of the first element of set, NULL for a NULL set (start of a FOREACH loop)."""
    return elem_addr(set, 0) if set else 0


@inline(.always)
def is_true(obj: UInt64, offset: Int) -> Bool:
    """A boolT field."""
    return u32(obj, offset) != 0


@inline(.always)
def facet_id(facet: UInt64) -> Int64:
    return Int64(Int32(u32(facet, FACET_id)))


@inline(.always)
def getid_(facet: UInt64) -> Int64:
    return facet_id(facet) if facet else -1


@inline(.always)
def fmax_(a: Float64, b: Float64) -> Float64:
    return b if a < b else a


@inline(.always)
def fabs_(a: Float64) -> Float64:
    return -a if a < 0 else a


@inline(.always)
def coord(p: UInt64, k: Int) -> Float64:
    return load[Float64](p + UInt64(k * 8))


@inline(.always)
def set_coord(p: UInt64, k: Int, value: Float64):
    store[Float64](p + UInt64(k * 8), value)


@inline(.always)
def row(rows: UInt64, i: Int) -> UInt64:
    return load[UInt64](rows + UInt64(i * 8))


@inline(.always)
def use_findbestnew(qh: UInt64) -> Float64:
    """qh_USEfindbestnew ? 2 : 1."""
    return 2.0 if zval_(qh, Ztotmerge) > 50 else 1.0


@inline(.always)
def search_dist(qh: UInt64) -> Float64:
    return use_findbestnew(qh) * (f64(qh, QH_max_outside) + 2.0 * f64(qh, QH_DISTround)
                                  + fmax_(f64(qh, QH_MINvisible), f64(qh, QH_MAXcoplanar)))


@inline(.always)
def dist_outside(qh: UInt64) -> Float64:
    var merging = 2.0 if is_true(qh, QH_MERGING) else 1.0
    return use_findbestnew(qh) * fmax_(merging * f64(qh, QH_MINoutside), f64(qh, QH_max_outside))


@inline(.always)
def ferr(qh: UInt64) -> UInt64:
    return ptr(qh, QH_ferr)


@inline(.always)
def furthest_id(qh: UInt64) -> Int64:
    return Int64(i32(qh, QH_furthest_id))


@inline(.always)
def next_visit_id(qh: UInt64) -> UInt32:
    """++qh->visit_id."""
    var visitid = u32(qh, QH_visit_id) + 1
    set_u32(qh, QH_visit_id, visitid)
    return visitid


# --- functions of other qhull sources ---

comptime qh_IDnone: Int32 = -3
comptime qh_IDinterior: Int32 = -2


def point_id(qh: UInt64, point: UInt64) -> Int32:
    """qh_pointid (poly_r.c): the id of a point (its index in qh.first_point, else after num_points in
    qh.other_points); qh_IDnone, qh_IDinterior or qh_IDunknown otherwise."""
    if not point or not qh:
        return qh_IDnone
    elif point == ptr(qh, QH_interior_point):
        return qh_IDinterior
    var first_point = ptr(qh, QH_first_point)
    var id: Int64
    if point >= first_point and point < first_point + UInt64(
            Int(i32(qh, QH_num_points) * i32(qh, QH_hull_dim)) * 8):
        var offset = Int64(point - first_point) // 8
        id = offset // Int64(i32(qh, QH_hull_dim))
    else:
        id = Int64(set_index(ptr(qh, QH_other_points), point))
        if id != -1:
            id += Int64(i32(qh, QH_num_points))
        else:
            return qh_IDunknown
    return Int32(id)


@inline(.always)
def pointid(qh: UInt64, point: UInt64) -> Int64:
    return Int64(point_id(qh, point))


# --- distance ---

@inline(.always)
def plane_distance_fixed[dim: Int](point: UInt64, normal: UInt64, offset: Float64) -> Float64:
    var d = offset
    comptime for k in range(dim):
        d = d + coord(point, k) * coord(normal, k)
    return d


@inline(.always)
def plane_distance(dim: Int, point: UInt64, facet: UInt64) -> Float64:
    """Keep the reference's left-to-right accumulation, including the offset."""
    var normal = ptr(facet, FACET_normal)
    var offset = f64(facet, FACET_offset)
    comptime for k in range(2, 5):
        if dim == k:
            return plane_distance_fixed[k](point, normal, offset)
    var d = offset
    for k in range(dim):
        d = d + coord(point, k) * coord(normal, k)
    return d


@inline(.always)
def distplane_impl[write_out: Bool](qh: UInt64, point: UInt64, facet: UInt64, dist_out: MaybeReal) raises QhullFailure -> Float64:
    var d = plane_distance(Int(i32(qh, QH_hull_dim)), point, facet)
    comptime if write_out:
        dist_out.value()[] = d
    zinc_(qh, Zdistplane)
    var randomdist = is_true(qh, QH_RANDOMdist)
    if not randomdist and i32(qh, QH_IStracing) < 4:
        return d
    if randomdist:
        var randr = random_int(qh)
        comptime if write_out:
            d = dist_out.value()[]
        d += (2.0 * randr / RANDOM_MAX - 1.0) * f64(qh, QH_RANDOMfactor) * f64(qh, QH_MAXabs_coord)
        comptime if write_out:
            dist_out.value()[] = d
    if i32(qh, QH_IStracing) >= 4:
        fprintf(qh, 8001, cptr(ferr(qh)), cformat("qh_distplane: "))
        comptime if write_out:
            d = dist_out.value()[]
        fprintf(qh, 8002, cptr(ferr(qh)), cformat(REAL_1), Float64(d))
        fprintf(qh, 8003, cptr(ferr(qh)), cformat("from p%d to f%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facet)))
    return d


@inline(.always)
def distplane(qh: UInt64, point: UInt64, facet: UInt64, dist_out: RealOut) raises QhullFailure:
    _ = distplane_impl[True](qh, point, facet, dist_out)


@inline(.always)
def distplane_value(qh: UInt64, point: UInt64, facet: UInt64) raises QhullFailure -> Float64:
    return distplane_impl[False](qh, point, facet, None)


# --- best facet for a point ---

def findbest(qh: UInt64, point: UInt64, startfacet: UInt64, bestoutside: UInt32, isnewfacets: UInt32,
             noupper: UInt32, dist_out: RealOut, isoutside_out: MaybeBool, numpart_out: IntOut) raises QhullFailure -> UInt64:
    """qh_findbest: the best facet for point, by a directed search from startfacet."""
    var dist = out_addr(dist_out)
    var isoutside = out_addr(isoutside_out)
    var numpart = out_addr(numpart_out)
    var bestdist = -REALmax / 2
    var bestfacet = UInt64(0)
    var lastfacet = UInt64(0)
    var oldtrace = i32(qh, QH_IStracing)
    var visitid = next_visit_id(qh)
    var numpartnew = Array[Int32, 1](fill=0)
    var testhorizon = True
    var minoutside = f64(qh, QH_MINoutside)
    zinc_(qh, Zfindbest)
    if i32(qh, QH_IStracing) >= 4 or (i32(qh, QH_TRACElevel) != 0 and i32(qh, QH_TRACEpoint) >= 0
                                      and Int64(i32(qh, QH_TRACEpoint)) == pointid(qh, point)):
        if i32(qh, QH_TRACElevel) > i32(qh, QH_IStracing):
            set_i32(qh, QH_IStracing, i32(qh, QH_TRACElevel))
        fprintf(qh, 8004, cptr(ferr(qh)), cformat("qh_findbest: point p%d starting at f%d isnewfacets? %d, unless %d exit if > %2.2g,"), Int32(pointid(qh, point)), Int32(facet_id(startfacet)), Int32(isnewfacets), Int32(bestoutside), Float64(minoutside))
        fprintf(qh, 8005, cptr(ferr(qh)), cformat(" testhorizon? %d, noupper? %d,"), Int32(1), Int32(noupper))
        fprintf(qh, 8006, cptr(ferr(qh)), cformat(" Last qh_addpoint p%d,"), Int32(furthest_id(qh)))
        fprintf(qh, 8007, cptr(ferr(qh)), cformat(" Last merge #%d, max_outside %2.2g\n"), Int32(zval_(qh, Ztotmerge)), Float64(f64(qh, QH_max_outside)))
    if isoutside:
        store[UInt32](isoutside, 1)
    var returned = False  # goto LABELreturn_best
    if not flag(startfacet, FACET_flipped_BIT):
        store[Int32](numpart, 1)
        distplane(qh, point, startfacet, out_at[Float64](dist))
        if (not bestoutside and load[Float64](dist) >= minoutside
                and (not flag(startfacet, FACET_upperdelaunay_BIT) or not noupper)):
            bestfacet = startfacet
            returned = True
        else:
            bestdist = load[Float64](dist)
            if not flag(startfacet, FACET_upperdelaunay_BIT):
                bestfacet = startfacet
    else:
        store[Int32](numpart, 0)
    if not returned:
        set_u32(startfacet, FACET_visitid, visitid)
        var facet = startfacet
        while facet:
            if i32(qh, QH_IStracing) >= 4:
                fprintf(qh, 4001, cptr(ferr(qh)), cformat("qh_findbest: neighbors of f%d, bestdist %2.2g f%d\n"), Int32(facet_id(facet)), Float64(bestdist), Int32(getid_(bestfacet)))
            lastfacet = facet
            var neighbor = UInt64(0)
            var neighbors = ptr(facet, FACET_neighbors)
            if neighbors:
                var neighborp = elem_addr(neighbors, 0)
                while True:
                    neighbor = load[UInt64](neighborp)
                    neighborp += 8
                    if not neighbor:
                        break
                    if not flag(neighbor, FACET_newfacet_BIT) and isnewfacets != 0:
                        continue
                    if u32(neighbor, FACET_visitid) == visitid:
                        continue
                    set_u32(neighbor, FACET_visitid, visitid)
                    if not flag(neighbor, FACET_flipped_BIT):
                        store[Int32](numpart, load[Int32](numpart) + 1)
                        distplane(qh, point, neighbor, out_at[Float64](dist))
                        var d = load[Float64](dist)
                        if d > bestdist:
                            if (not bestoutside and d >= minoutside
                                    and (not flag(neighbor, FACET_upperdelaunay_BIT) or not noupper)):
                                bestfacet = neighbor
                                returned = True
                                break
                            if not flag(neighbor, FACET_upperdelaunay_BIT):
                                bestfacet = neighbor
                                bestdist = d
                                break
                            elif not bestfacet:
                                bestdist = d
                                break
            if returned:
                break
            facet = neighbor
    if not returned:
        var best = Array[Float64, 1](fill=bestdist)
        if isnewfacets:
            if not bestfacet:
                best[0] = -REALmax / 2
                bestfacet = findbestnew(qh, point, ptr(qh, QH_newfacet_list), out_ptr(best), bestoutside,
                                        maybe_at[UInt32](isoutside), out_ptr(numpartnew))
                testhorizon = False
            elif not is_true(qh, QH_findbest_notsharp) and best[0] < -f64(qh, QH_DISTround):
                if sharpnewfacets(qh):
                    zinc_(qh, Zfindnewsharp)
                    bestfacet = findbestnew(qh, point, bestfacet, out_ptr(best), bestoutside, maybe_at[UInt32](isoutside),
                                            out_ptr(numpartnew))
                    testhorizon = False
                    set_u32(qh, QH_findbestnew, 1)
                else:
                    set_u32(qh, QH_findbest_notsharp, 1)
        if not bestfacet:
            bestfacet = findbestlower(qh, lastfacet, point, out_ptr(best), out_at[Int32](numpart))
        if testhorizon:
            bestfacet = findbesthorizon(qh, 0, point, bestfacet, noupper, out_ptr(best), out_ptr(numpartnew))
        store[Float64](dist, best[0])
        if isoutside != 0 and best[0] < minoutside:
            store[UInt32](isoutside, 0)
    zadd_(qh, Zfindbesttot, load[Int32](numpart))
    zmax_(qh, Zfindbestmax, load[Int32](numpart))
    store[Int32](numpart, load[Int32](numpart) + numpartnew[0])
    set_i32(qh, QH_IStracing, oldtrace)
    return bestfacet


def findbesthorizon(qh: UInt64, ischeckmax: UInt32, point: UInt64, startfacet: UInt64, noupper: UInt32,
                    bestdist_out: RealOut, numpart_out: IntOut) raises QhullFailure -> UInt64:
    """qh_findbesthorizon: the best facet among the horizon (and coplanar) facets of startfacet."""
    var bestdist = out_addr(bestdist_out)
    var numpart = out_addr(numpart_out)
    var bestfacet = startfacet
    var best_value = load[Float64](bestdist)
    var nextfacet = UInt64(0)
    var numpartinit = load[Int32](numpart)
    var numpart_current = numpartinit
    var dim = Int(i32(qh, QH_hull_dim))
    var fast = not is_true(qh, QH_RANDOMdist) and i32(qh, QH_IStracing) < 4
    var numcoplanar = Int32(0)
    var numfacet = Int32(0)
    var visitid = next_visit_id(qh)
    var newbest = False
    if not ischeckmax:
        zinc_(qh, Zfindhorizon)
    else:
        if (not is_true(qh, QH_ONLYgood) or flag(startfacet, FACET_good_BIT)) \
                and best_value > f64(startfacet, FACET_maxoutside):
            set_f64(startfacet, FACET_maxoutside, best_value)
    var searchdist = search_dist(qh)
    var minsearch = best_value - searchdist
    if ischeckmax:
        if minsearch > -searchdist:
            minsearch = -searchdist
    var coplanarfacetset_size = Int32(0)
    set_u32(startfacet, FACET_visitid, visitid)
    var facet = startfacet
    var minoutside = f64(qh, QH_MINoutside)
    while True:
        numfacet += 1
        var is_5x_minsearch = (ischeckmax != 0 and bits(facet, FACET_nummerge_BIT, FACET_nummerge_WIDTH) > 10
                               and set_size(qh, ptr(facet, FACET_neighbors)) > 100)
        if i32(qh, QH_IStracing) >= 4:
            fprintf(qh, 4002, cptr(ferr(qh)), cformat("qh_findbesthorizon: test neighbors of f%d bestdist %2.2g f%d ischeckmax? %d noupper? %d "
                      "minsearch %2.2g is_5x? %d searchdist %2.2g\n"), Int32(facet_id(facet)), Float64(load[Float64](bestdist)), Int32(getid_(bestfacet)), Int32(ischeckmax), Int32(noupper), Float64(minsearch), Int32(1 if is_5x_minsearch else 0), Float64(searchdist))
        var neighbors = ptr(facet, FACET_neighbors)
        if neighbors:
            var neighborp = elem_addr(neighbors, 0)
            while True:
                var neighbor = load[UInt64](neighborp)
                neighborp += 8
                if not neighbor:
                    break
                if u32(neighbor, FACET_visitid) == visitid:
                    continue
                set_u32(neighbor, FACET_visitid, visitid)
                if not flag(neighbor, FACET_flipped_BIT):
                    var d: Float64
                    if fast:
                        d = plane_distance(dim, point, neighbor)
                        zinc_(qh, Zdistplane)
                        numpart_current += 1
                    else:
                        d = distplane_value(qh, point, neighbor)
                        numpart_current = load[Int32](numpart) + 1
                        best_value = load[Float64](bestdist)
                    store[Int32](numpart, numpart_current)
                    if d > best_value:
                        if (not flag(neighbor, FACET_upperdelaunay_BIT) or ischeckmax != 0
                                or (noupper == 0 and d >= minoutside)):
                            if not ischeckmax:
                                minsearch = d - searchdist
                                if d > best_value + searchdist:
                                    zinc_(qh, Zfindjump)
                                    coplanarfacetset_size = 0
                            bestfacet = neighbor
                            best_value = d
                            store[Float64](bestdist, d)
                            newbest = True
                    elif is_5x_minsearch:
                        if d < 5.0 * minsearch:
                            continue
                    elif d < minsearch:
                        continue
                    if ischeckmax != 0 and d > f64(neighbor, FACET_maxoutside):
                        set_f64(neighbor, FACET_maxoutside, d)
                if nextfacet:
                    numcoplanar += 1
                    var coplanarset = ptr(qh, QH_coplanarfacetset)
                    if not coplanarfacetset_size:
                        store[UInt64](elem_addr(coplanarset, 0), nextfacet)
                        set_truncate_(coplanarset, 1)
                    else:
                        set_append(qh, out_at[UInt64](qh + UInt64(QH_coplanarfacetset)), nextfacet)
                    coplanarfacetset_size += 1
                nextfacet = neighbor
        facet = nextfacet
        if facet:
            nextfacet = 0
        elif not coplanarfacetset_size:
            break
        else:
            coplanarfacetset_size -= 1
            if not coplanarfacetset_size:
                var coplanarset = ptr(qh, QH_coplanarfacetset)
                facet = elem(coplanarset, 0)
                set_truncate_(coplanarset, 0)
            else:
                facet = set_dellast(ptr(qh, QH_coplanarfacetset))
    if not ischeckmax:
        zadd_(qh, Zfindhorizontot, load[Int32](numpart) - numpartinit)
        zmax_(qh, Zfindhorizonmax, load[Int32](numpart) - numpartinit)
        if newbest:
            zinc_(qh, Znewbesthorizon)
    if i32(qh, QH_IStracing) >= 4:
        fprintf(qh, 4003, cptr(ferr(qh)), cformat("qh_findbesthorizon: p%d, newbest? %d, bestfacet f%d, bestdist %2.2g, numfacet %d, "
                  "coplanarfacets %d, numdist %d\n"), Int32(pointid(qh, point)), Int32(1 if newbest else 0), Int32(getid_(bestfacet)), Float64(load[Float64](bestdist)), Int32(numfacet), Int32(numcoplanar), Int32(load[Int32](numpart) - numpartinit))
    return bestfacet


@inline(.always)
def set_truncate_(set: UInt64, size: Int32):
    """SETtruncate_(set, size)."""
    store[Int32](elem_addr(set, maxsize(set)), size + 1)
    store[UInt64](elem_addr(set, size), 0)


def scan_new_facets[fixed_dim: Int](qh: UInt64, point: UInt64, startfacet: UInt64,
                                    visitid: UInt32, minoutside: Float64, distoutside: Float64,
                                    isdistoutside: Bool) -> Tuple[UInt64, Float64, Float64, Int32, Bool]:
    """Untraced, unperturbed distance search. Keep the point and counters local."""
    var bestdist = -REALmax / 2
    var bestfacet: UInt64 = 0
    var lastdist = 0.0
    var count: Int32 = 0
    var facet = startfacet
    var dim = Int(i32(qh, QH_hull_dim))
    for pass_index in range(2):
        while facet and ptr(facet, FACET_next):
            if facet == startfacet and pass_index != 0:
                break
            set_u32(facet, FACET_visitid, visitid)
            if not flag(facet, FACET_flipped_BIT):
                var d: Float64
                comptime if fixed_dim:
                    d = plane_distance_fixed[fixed_dim](point, ptr(facet, FACET_normal), f64(facet, FACET_offset))
                else:
                    d = plane_distance(dim, point, facet)
                count += 1
                lastdist = d
                if d > bestdist and (not flag(facet, FACET_upperdelaunay_BIT) or d >= minoutside):
                    bestfacet = facet
                    if isdistoutside and d >= distoutside:
                        return (bestfacet, bestdist, lastdist, count, True)
                    bestdist = d
            facet = ptr(facet, FACET_next)
        facet = ptr(qh, QH_newfacet_list)
    return (bestfacet, bestdist, lastdist, count, False)


def scan_new_facets_dispatch(qh: UInt64, point: UInt64, startfacet: UInt64, visitid: UInt32,
                             minoutside: Float64, distoutside: Float64,
                             isdistoutside: Bool) -> Tuple[UInt64, Float64, Float64, Int32, Bool]:
    var dim = Int(i32(qh, QH_hull_dim))
    comptime for k in range(2, 5):
        if dim == k:
            return scan_new_facets[k](qh, point, startfacet, visitid, minoutside, distoutside, isdistoutside)
    return scan_new_facets[0](qh, point, startfacet, visitid, minoutside, distoutside, isdistoutside)


def findbestnew(qh: UInt64, point: UInt64, startfacet: UInt64, dist_out: RealOut, bestoutside: UInt32,
                isoutside_out: MaybeBool, numpart_out: IntOut) raises QhullFailure -> UInt64:
    """qh_findbestnew: the best new facet for point (all new facets, then their horizon)."""
    var dist = out_addr(dist_out)
    var isoutside = out_addr(isoutside_out)
    var numpart = out_addr(numpart_out)
    var bestdist = -REALmax / 2
    var bestfacet = UInt64(0)
    var oldtrace = i32(qh, QH_IStracing)
    var visitid = next_visit_id(qh)
    var distoutside = 0.0
    var isdistoutside: Bool
    if not startfacet or not ptr(startfacet, FACET_next):
        if is_true(qh, QH_MERGING):
            fprintf(qh, 6001, cptr(ferr(qh)), cformat("qhull topology error (qh_findbestnew): merging has formed and deleted a "
                    "cone of new facets.  Can not continue.\n"))
            errexit(qh, qh_ERRtopology)
        else:
            fprintf(qh, 6002, cptr(ferr(qh)), cformat("qhull internal error (qh_findbestnew): no new facets for point p%d\n"), Int32(furthest_id(qh)))
            errexit(qh, qh_ERRqhull)
    zinc_(qh, Zfindnew)
    if is_true(qh, QH_BESToutside) or bestoutside != 0:
        isdistoutside = False
    else:
        isdistoutside = True
        distoutside = dist_outside(qh)
    if isoutside:
        store[UInt32](isoutside, 1)
    store[Int32](numpart, 0)
    if i32(qh, QH_IStracing) >= 4 or (i32(qh, QH_TRACElevel) != 0 and i32(qh, QH_TRACEpoint) >= 0
                                      and Int64(i32(qh, QH_TRACEpoint)) == pointid(qh, point)):
        if i32(qh, QH_TRACElevel) > i32(qh, QH_IStracing):
            set_i32(qh, QH_IStracing, i32(qh, QH_TRACElevel))
        fprintf(qh, 8008, cptr(ferr(qh)), cformat("qh_findbestnew: point p%d facet f%d. Stop? %d if dist > %2.2g,"), Int32(pointid(qh, point)), Int32(facet_id(startfacet)), Int32(1 if isdistoutside else 0), Float64(distoutside))
        fprintf(qh, 8009, cptr(ferr(qh)), cformat(" Last qh_addpoint p%d, qh.visit_id %d, vertex_visit %d,"), Int32(furthest_id(qh)), Int32(visitid), Int32(i32(qh, QH_vertex_visit)))
        fprintf(qh, 8010, cptr(ferr(qh)), cformat(" Last merge #%d\n"), Int32(zval_(qh, Ztotmerge)))
    var returned = False  # goto LABELreturn_bestnew
    var minoutside = f64(qh, QH_MINoutside)
    if not is_true(qh, QH_RANDOMdist) and i32(qh, QH_IStracing) < 4:
        var scanned = scan_new_facets_dispatch(qh, point, startfacet, visitid, minoutside, distoutside, isdistoutside)
        bestfacet = scanned[0]
        bestdist = scanned[1]
        var count = scanned[3]
        returned = scanned[4]
        if count:
            store[Float64](dist, scanned[2])
            store[Int32](numpart, count)
            zadd_(qh, Zdistplane, count)
    else:
        var facet = startfacet
        for i in range(2):
            if facet:
                while facet and ptr(facet, FACET_next):
                    if facet == startfacet and i != 0:
                        break
                    set_u32(facet, FACET_visitid, visitid)
                    if not flag(facet, FACET_flipped_BIT):
                        distplane(qh, point, facet, out_at[Float64](dist))
                        store[Int32](numpart, load[Int32](numpart) + 1)
                        var d = load[Float64](dist)
                        if d > bestdist:
                            if not flag(facet, FACET_upperdelaunay_BIT) or d >= minoutside:
                                bestfacet = facet
                                if isdistoutside and d >= distoutside:
                                    returned = True
                                    break
                                bestdist = d
                    facet = ptr(facet, FACET_next)
            if returned:
                break
            facet = ptr(qh, QH_newfacet_list)
    if not returned:
        var best = Array[Float64, 1](fill=bestdist)
        bestfacet = findbesthorizon(qh, 0, point, bestfacet if bestfacet else startfacet, 0, out_ptr(best),
                                    out_at[Int32](numpart))
        store[Float64](dist, best[0])
        if isoutside != 0 and load[Float64](dist) < minoutside:
            store[UInt32](isoutside, 0)
    zadd_(qh, Zfindnewtot, load[Int32](numpart))
    zmax_(qh, Zfindnewmax, load[Int32](numpart))
    if i32(qh, QH_IStracing) >= 4:
        fprintf(qh, 4004, cptr(ferr(qh)), cformat("qh_findbestnew: bestfacet f%d bestdist %2.2g for p%d f%d bestoutside? %d \n"), Int32(getid_(bestfacet)), Float64(load[Float64](dist)), Int32(pointid(qh, point)), Int32(facet_id(startfacet)), Int32(bestoutside))
    set_i32(qh, QH_IStracing, oldtrace)
    return bestfacet


# --- hyperplanes ---

def backnormal(qh: UInt64, rows: UInt64, numrow: Int32, numcol: Int32, sign: UInt32, normal: UInt64,
               nearzero_out: BoolOut) raises QhullFailure:
    """qh_backnormal: the normal of an upper-triangular matrix by back substitution."""
    var nearzero = out_addr(nearzero_out)
    var zerocol = Int32(-1)
    var signval = -1.0 if sign else 1.0
    var np = Int(numcol) - 1
    set_coord(normal, np, signval)
    np -= 1
    var mindenom_2 = f64(qh, QH_MINdenom_2)
    var i = Int(numrow)
    while i > 0:
        i -= 1
        set_coord(normal, np, 0.0)
        var ai = row(rows, i) + UInt64((i + 1) * 8)
        var ak = np + 1
        for _ in range(i + 1, Int(numcol)):
            set_coord(normal, np, coord(normal, np) - load[Float64](ai) * coord(normal, ak))
            ai += 8
            ak += 1
        var diagonal = coord(row(rows, i), i)
        if fabs_(diagonal) > mindenom_2:
            set_coord(normal, np, coord(normal, np) / diagonal)
            np -= 1
        else:
            var waszero = Array[UInt32, 1](fill=0)
            set_coord(normal, np, divzero(coord(normal, np), diagonal, f64(qh, QH_MINdenom_1_2),
                                          out_ptr(waszero)))
            if waszero[0]:
                zerocol = Int32(i)
                set_coord(normal, np, signval)
                np -= 1
                for t in range(np + 2, Int(numcol)):
                    set_coord(normal, t, 0.0)
            else:
                np -= 1
    if zerocol != -1:
        store[UInt32](nearzero, 1)
        if i32(qh, QH_IStracing) >= 4:
            fprintf(qh, 4005, cptr(ferr(qh)), cformat("qh_backnormal: zero diagonal at column %d.\n"), Int32(-1))
        zinc_(qh, Zback0)
        joggle_restart(qh, "zero diagonal on back substitution")


@inline(.always)
def eliminate_columns(ai: UInt64, ak: UInt64, count: Int, factor: Float64):
    """Independent column updates; retain the scalar order for overlapping rows."""
    comptime width = simd_width_of[DType.float64]()
    var i = 0
    var size = UInt64(count) * 8
    if count >= width and (ai + size <= ak or ak + size <= ai):
        var target = Pointer[Float64, MutUntrackedOrigin](unsafe_from_address=Int(ai))
        var source = Pointer[Float64, MutUntrackedOrigin](unsafe_from_address=Int(ak))
        var factors = SIMD[DType.float64, width](factor)
        while i + width <= count:
            var a = target.unsafe_load[width=width, alignment=8](i)
            var b = source.unsafe_load[width=width, alignment=8](i)
            target.unsafe_store[alignment=8](i, a - factors * b)
            i += width
    for j in range(i, count):
        var address = ai + UInt64(j * 8)
        store[Float64](address, load[Float64](address) - factor * load[Float64](ak + UInt64(j * 8)))


def gausselim(qh: UInt64, rows: UInt64, numrow: Int32, numcol: Int32, sign_out: BoolOut,
              nearzero_out: BoolOut) raises QhullFailure:
    var sign = out_addr(sign_out)
    var nearzero = out_addr(nearzero_out)
    var pivot_abs = 0.0
    var nearzero_table = ptr(qh, QH_NEARzero)
    store[UInt32](nearzero, 0)
    for k in range(Int(numrow)):
        pivot_abs = fabs_(coord(row(rows, k), k))
        var pivoti = k
        for i in range(k + 1, Int(numrow)):
            var temp = fabs_(coord(row(rows, i), k))
            if temp > pivot_abs:
                pivot_abs = temp
                pivoti = i
        if pivoti != k:
            var rowp = row(rows, pivoti)
            store[UInt64](rows + UInt64(pivoti * 8), row(rows, k))
            store[UInt64](rows + UInt64(k * 8), rowp)
            store[UInt32](sign, load[UInt32](sign) ^ 1)
        if pivot_abs <= coord(nearzero_table, k):
            store[UInt32](nearzero, 1)
            if pivot_abs == 0.0:
                if i32(qh, QH_IStracing) >= 4:
                    fprintf(qh, 8011, cptr(ferr(qh)), cformat("qh_gausselim: 0 pivot at column %d. (%2.2g < %2.2g)\n"), Int32(k), Float64(pivot_abs), Float64(f64(qh, QH_DISTround)))
                    printmatrix(qh, ferr(qh), cstr("Matrix:"), rows, numrow, numcol)
                zinc_(qh, Zgauss0)
                joggle_restart(qh, "zero pivot for Gaussian elimination")
                continue
        var pivotrow = row(rows, k) + UInt64(k * 8)
        var pivot = load[Float64](pivotrow)
        pivotrow += 8
        for i in range(k + 1, Int(numrow)):
            var ai = row(rows, i) + UInt64(k * 8)
            var n = load[Float64](ai) / pivot
            ai += 8
            eliminate_columns(ai, pivotrow, Int(numcol) - (k + 1), n)
    wmin_(qh, Wmindenom, pivot_abs)
    if i32(qh, QH_IStracing) >= 5:
        printmatrix(qh, ferr(qh), cstr("qh_gausselem: result"), rows, numrow, numcol)


def getangle(qh: UInt64, vect1: UInt64, vect2: UInt64) raises QhullFailure -> Float64:
    """qh_getangle: the dot product of two hull_dim vectors."""
    var angle = 0.0
    for k in range(Int(i32(qh, QH_hull_dim))):
        angle += coord(vect1, k) * coord(vect2, k)
    if is_true(qh, QH_RANDOMdist):
        var randr = random_int(qh)
        angle += (2.0 * randr / RANDOM_MAX - 1.0) * f64(qh, QH_RANDOMfactor)
    if i32(qh, QH_IStracing) >= 4:
        fprintf(qh, 4006, cptr(ferr(qh)), cformat("qh_getangle: %4.4g\n"), Float64(angle))
    return angle


def getcenter(qh: UInt64, vertices: UInt64) raises QhullFailure -> UInt64:
    """qh_getcenter: the arithmetic center of a set of vertices (qh_memalloc'd)."""
    var count = set_size(qh, vertices)
    if count < 2:
        fprintf(qh, 6003, cptr(ferr(qh)), cformat("qhull internal error (qh_getcenter): not defined for %d points\n"), Int32(count))
        errexit(qh, qh_ERRqhull)
    var center = mem_alloc(qh, i32(qh, QH_normal_size))
    for k in range(Int(i32(qh, QH_hull_dim))):
        var c = 0.0
        if vertices:
            var vertexp = elem_addr(vertices, 0)
            while True:
                var vertex = load[UInt64](vertexp)
                vertexp += 8
                if not vertex:
                    break
                c += coord(ptr(vertex, VERTEX_point), k)
        set_coord(center, k, c / Float64(count))
    return center


def getcentrum(qh: UInt64, facet: UInt64) raises QhullFailure -> UInt64:
    """qh_getcentrum: the center of facet's vertices projected onto its hyperplane."""
    var dist: Float64
    var point = getcenter(qh, ptr(facet, FACET_vertices))
    zinc_(qh, Zcentrumtests)
    dist = distplane_value(qh, point, facet)
    var centrum = projectpoint(qh, point, facet, dist)
    mem_free(qh, point, i32(qh, QH_normal_size))
    if i32(qh, QH_IStracing) >= 4:
        fprintf(qh, 4007, cptr(ferr(qh)), cformat("qh_getcentrum: for f%d, %d vertices dist= %2.2g\n"), Int32(facet_id(facet)), Int32(set_size(qh, ptr(facet, FACET_vertices))), Float64(dist))
    return centrum


def getdistance(qh: UInt64, facet: UInt64, neighbor: UInt64, mindist_out: RealOut, maxdist_out: RealOut) raises QhullFailure -> Float64:
    """qh_getdistance: the min and max distance of facet's vertices (not in neighbor) to neighbor."""
    var dist: Float64 = 0
    var facet_vertices = ptr(facet, FACET_vertices)
    var neighbor_vertices = ptr(neighbor, FACET_vertices)
    if facet_vertices:
        var vertexp = elem_addr(facet_vertices, 0)
        while load[UInt64](vertexp):
            set_flag(load[UInt64](vertexp), VERTEX_seen_BIT, False)
            vertexp += 8
    if neighbor_vertices:
        var vertexp = elem_addr(neighbor_vertices, 0)
        while load[UInt64](vertexp):
            set_flag(load[UInt64](vertexp), VERTEX_seen_BIT, True)
            vertexp += 8
    var mind = 0.0
    var maxd = 0.0
    if facet_vertices:
        var vertexp = elem_addr(facet_vertices, 0)
        while True:
            var vertex = load[UInt64](vertexp)
            vertexp += 8
            if not vertex:
                break
            if not flag(vertex, VERTEX_seen_BIT):
                zinc_(qh, Zbestdist)
                dist = distplane_value(qh, ptr(vertex, VERTEX_point), neighbor)
                if dist < mind:
                    mind = dist
                elif dist > maxd:
                    maxd = dist
    store[Float64](out_addr(mindist_out), mind)
    store[Float64](out_addr(maxdist_out), maxd)
    mind = -mind
    if maxd > mind:
        return maxd
    return mind


def normalize2(qh: UInt64, normal: UInt64, dim: Int32, toporient: UInt32, minnorm: UInt64, ismin: UInt64) raises QhullFailure:
    """qh_normalize2: normalizes normal (negated unless toporient); sets *ismin if norm < *minnorm."""
    var norm = 0.0
    if dim == 2:
        var n0 = coord(normal, 0)
        var n1 = coord(normal, 1)
        norm = sqrt(n0 * n0 + n1 * n1)
    elif dim == 3:
        var n0 = coord(normal, 0)
        var n1 = coord(normal, 1)
        var n2 = coord(normal, 2)
        norm = sqrt(n0 * n0 + n1 * n1 + n2 * n2)
    elif dim == 4:
        var n0 = coord(normal, 0)
        var n1 = coord(normal, 1)
        var n2 = coord(normal, 2)
        var n3 = coord(normal, 3)
        norm = sqrt(n0 * n0 + n1 * n1 + n2 * n2 + n3 * n3)
    elif dim > 4:
        var n0 = coord(normal, 0)
        var n1 = coord(normal, 1)
        var n2 = coord(normal, 2)
        var n3 = coord(normal, 3)
        norm = n0 * n0 + n1 * n1 + n2 * n2 + n3 * n3
        for k in range(4, Int(dim)):
            norm += coord(normal, k) * coord(normal, k)
        norm = sqrt(norm)
    if minnorm:
        store[UInt32](ismin, UInt32(1) if norm < load[Float64](minnorm) else UInt32(0))
    wmin_(qh, Wmindenom, norm)
    if norm > f64(qh, QH_MINdenom):
        if not toporient:
            norm = -norm
        set_coord(normal, 0, coord(normal, 0) / norm)
        set_coord(normal, 1, coord(normal, 1) / norm)
        for k in range(2, Int(dim)):
            set_coord(normal, k, coord(normal, k) / norm)
    elif norm == 0.0:
        var temp = sqrt(1.0 / Float64(dim))
        for k in range(Int(dim)):
            set_coord(normal, k, temp)
    else:
        if not toporient:
            norm = -norm
        var mindenom_1 = f64(qh, QH_MINdenom_1)
        for k in range(Int(dim)):
            var zerodiv = Array[UInt32, 1](fill=0)
            var temp = divzero(coord(normal, k), norm, mindenom_1, out_ptr(zerodiv))
            if not zerodiv[0]:
                set_coord(normal, k, temp)
            else:
                var maxp = maxabsval(normal, dim)
                var unit = 1.0 if load[Float64](maxp) * norm >= 0.0 else -1.0
                for j in range(Int(dim)):
                    set_coord(normal, j, 0.0)
                store[Float64](maxp, unit)
                zinc_(qh, Znearlysingular)
                if i32(qh, QH_IStracing):
                    fprintf(qh, 1, cptr(ferr(qh)), cformat("qh_normalize: norm=%2.2g too small during p%d\n"), Float64(norm), Int32(furthest_id(qh)))
                return


def projectpoint(qh: UInt64, point: UInt64, facet: UInt64, dist: Float64) raises QhullFailure -> UInt64:
    """qh_projectpoint: point projected onto facet's hyperplane (qh_memalloc'd)."""
    var newpoint = mem_alloc_quick(qh, i32(qh, QH_normal_size))
    var normal = ptr(facet, FACET_normal)
    for k in range(Int(i32(qh, QH_hull_dim))):
        set_coord(newpoint, k, coord(point, k) - dist * coord(normal, k))
    return newpoint


@inline(.always)
def det2_(a1: Float64, a2: Float64, b1: Float64, b2: Float64) -> Float64:
    return a1 * b2 - a2 * b1


@inline(.always)
def det3_(a1: Float64, a2: Float64, a3: Float64, b1: Float64, b2: Float64, b3: Float64, c1: Float64, c2: Float64,
          c3: Float64) -> Float64:
    return a1 * det2_(b2, b3, c2, c3) - b1 * det2_(a2, a3, c2, c3) + c1 * det2_(a2, a3, b2, b3)


@inline(.always)
def d_(rows: UInt64, p1: Int, p2: Int, axis: Int) -> Float64:
    """dX, dY, dZ, dW (axis 0..3): rows[p1][axis] - rows[p2][axis]."""
    return coord(row(rows, p1), axis) - coord(row(rows, p2), axis)


def checkflipped(qh: UInt64, facet: UInt64, distp_out: MaybeReal, allerror: UInt32) raises QhullFailure -> UInt32:
    """qh_checkflipped (poly_r.c): False (and sets f.flipped) if qh.interior_point is above the facet."""
    var distp = out_addr(distp_out)
    if flag(facet, FACET_flipped_BIT) and not distp:
        return 0
    var dist: Float64
    zinc_(qh, Zdistcheck)
    dist = distplane_value(qh, ptr(qh, QH_interior_point), facet)
    if distp:
        store[Float64](distp, dist)
    if (allerror != 0 and dist >= -f64(qh, QH_DISTround)) or (allerror == 0 and dist > 0.0):
        set_flag(facet, FACET_flipped_BIT, True)
        if i32(qh, QH_IStracing) != 0:  # trace0
            fprintf(qh, 19, cptr(ferr(qh)), cformat("qh_checkflipped: facet f%d flipped, allerror? %d, distance= %6.12g during p%d\n"), Int32(facet_id(facet)), Int32(allerror), Float64(dist), Int32(furthest_id(qh)))
        if i32(qh, QH_num_facets) > i32(qh, QH_hull_dim) + 1:
            zinc_(qh, Zflippedfacets)
            joggle_restart(qh, "flipped facet")
        return 0
    return 1


def setfacetplane(qh: UInt64, facet: UInt64) raises QhullFailure:
    """qh_setfacetplane: facet's normal and offset from its vertices."""
    var normsize = i32(qh, QH_normal_size)
    var oldtrace = Int32(0)
    var dist: Float64 = 0
    var vertices = ptr(facet, FACET_vertices)
    var point0 = ptr(elem(vertices, 0), VERTEX_point)
    var nearzero = Array[UInt32, 1](fill=0)
    var dim = Int(i32(qh, QH_hull_dim))
    zinc_(qh, Zsetplane)
    if not ptr(facet, FACET_normal):
        set_ptr(facet, FACET_normal, mem_alloc_quick(qh, normsize))
    if facet == ptr(qh, QH_tracefacet):
        oldtrace = i32(qh, QH_IStracing)
        set_i32(qh, QH_IStracing, 5)
        fprintf(qh, 8012, cptr(ferr(qh)), cformat("qh_setfacetplane: facet f%d created.\n"), Int32(facet_id(facet)))
        fprintf(qh, 8013, cptr(ferr(qh)), cformat("  Last point added to hull was p%d."), Int32(furthest_id(qh)))
        if zval_(qh, Ztotmerge):
            fprintf(qh, 8014, cptr(ferr(qh)), cformat("  Last merge was #%d."), Int32(zval_(qh, Ztotmerge)))
        fprintf(qh, 8015, cptr(ferr(qh)), cformat("\n\nCurrent summary is:\n"))
        printsummary(qh, ferr(qh))
    var gm_row = ptr(qh, QH_gm_row)
    var toporient = UInt32(1) if flag(facet, FACET_toporient_BIT) else UInt32(0)
    var offset = facet + UInt64(FACET_offset)
    if dim <= 4:
        var i = 0
        if is_true(qh, QH_RANDOMdist):
            var gmcoord = ptr(qh, QH_gm_matrix)
            var vertexp = elem_addr(vertices, 0)
            while True:
                var vertex = load[UInt64](vertexp)
                vertexp += 8
                if not vertex:
                    break
                store[UInt64](gm_row + UInt64(i * 8), gmcoord)
                i += 1
                var c = ptr(vertex, VERTEX_point)
                for _ in range(dim):
                    store[Float64](gmcoord, load[Float64](c)
                                   * randomfactor(qh, f64(qh, QH_RANDOMa), f64(qh, QH_RANDOMb)))
                    gmcoord += 8
                    c += 8
        else:
            var vertexp = elem_addr(vertices, 0)
            while True:
                var vertex = load[UInt64](vertexp)
                vertexp += 8
                if not vertex:
                    break
                store[UInt64](gm_row + UInt64(i * 8), ptr(vertex, VERTEX_point))
                i += 1
        sethyperplane_det(qh, Int32(dim), gm_row, point0, toporient, ptr(facet, FACET_normal),
                          out_at[Float64](offset), out_ptr(nearzero))
    if dim > 4 or nearzero[0]:
        var i = 0
        var gmcoord = ptr(qh, QH_gm_matrix)
        var vertexp = elem_addr(vertices, 0)
        while True:
            var vertex = load[UInt64](vertexp)
            vertexp += 8
            if not vertex:
                break
            var vpoint = ptr(vertex, VERTEX_point)
            if vpoint != point0:
                store[UInt64](gm_row + UInt64(i * 8), gmcoord)
                i += 1
                for k in range(dim):
                    store[Float64](gmcoord, coord(vpoint, k) - coord(point0, k))
                    gmcoord += 8
        store[UInt64](gm_row + UInt64(i * 8), gmcoord)
        if is_true(qh, QH_RANDOMdist):
            gmcoord = ptr(qh, QH_gm_matrix)
            for _ in range(dim - 1):
                for _ in range(dim):
                    store[Float64](gmcoord, load[Float64](gmcoord)
                                   * randomfactor(qh, f64(qh, QH_RANDOMa), f64(qh, QH_RANDOMb)))
                    gmcoord += 8
        sethyperplane_gauss(qh, Int32(dim), gm_row, point0, toporient, ptr(facet, FACET_normal),
                            out_at[Float64](offset), out_ptr(nearzero))
        if nearzero[0]:
            if orientoutside(qh, facet):
                if i32(qh, QH_IStracing):
                    fprintf(qh, 2, cptr(ferr(qh)), cformat("qh_setfacetplane: flipped orientation due to nearzero gauss and "
                            "interior_point test.  During p%d\n"), Int32(furthest_id(qh)))
    set_flag(facet, FACET_upperdelaunay_BIT, False)
    if is_true(qh, QH_DELAUNAY):
        var last = coord(ptr(facet, FACET_normal), dim - 1)
        if is_true(qh, QH_UPPERdelaunay):
            if last >= f64(qh, QH_ANGLEround) * ZERO_DELAUNAY:
                set_flag(facet, FACET_upperdelaunay_BIT, True)
        else:
            if last > -f64(qh, QH_ANGLEround) * ZERO_DELAUNAY:
                set_flag(facet, FACET_upperdelaunay_BIT, True)
    if (is_true(qh, QH_PRINTstatistics) or i32(qh, QH_IStracing) != 0 or i32(qh, QH_TRACElevel) != 0
            or f64(qh, QH_JOGGLEmax) < REALmax):
        set_u32(qh, QH_old_randomdist, u32(qh, QH_RANDOMdist))
        set_u32(qh, QH_RANDOMdist, 0)
        var vertexp = elem_addr(vertices, 0)
        while True:
            var vertex = load[UInt64](vertexp)
            vertexp += 8
            if not vertex:
                break
            if ptr(vertex, VERTEX_point) != point0:
                var istrace = False
                zinc_(qh, Zdiststat)
                dist = distplane_value(qh, ptr(vertex, VERTEX_point), facet)
                var d = fabs_(dist)
                zinc_(qh, Znewvertex)
                wadd_(qh, Wnewvertex, d)
                if d > wval_(qh, Wnewvertexmax):
                    set_wval(qh, Wnewvertexmax, d)
                    if d > f64(qh, QH_max_outside):
                        set_f64(qh, QH_max_outside, d)
                        if d > f64(qh, QH_TRACEdist):
                            istrace = True
                elif -d > f64(qh, QH_TRACEdist):
                    istrace = True
                if istrace:
                    fprintf(qh, 3060, cptr(ferr(qh)), cformat("qh_setfacetplane: ====== vertex p%d(v%d) increases max_outside "
                              "to %2.2g for new facet f%d last p%d\n"), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(u32(vertex, VERTEX_id)), Float64(d), Int32(facet_id(facet)), Int32(furthest_id(qh)))
                    errprint(qh, cstr("DISTANT"), facet, 0, 0, 0)
        set_u32(qh, QH_RANDOMdist, u32(qh, QH_old_randomdist))
    if i32(qh, QH_IStracing) >= 4:
        fprintf(qh, 8017, cptr(ferr(qh)), cformat("qh_setfacetplane: f%d offset %2.2g normal: "), Int32(facet_id(facet)), Float64(f64(facet, FACET_offset)))
        for k in range(dim):
            fprintf(qh, 8018, cptr(ferr(qh)), cformat("%2.2g "), Float64(coord(ptr(facet, FACET_normal), k)))
        fprintf(qh, 8019, cptr(ferr(qh)), cformat("\n"))
    _ = checkflipped(qh, facet, None, 1)
    if facet == ptr(qh, QH_tracefacet):
        set_i32(qh, QH_IStracing, oldtrace)
        printfacet(qh, ferr(qh), facet)


def sethyperplane_det(qh: UInt64, dim: Int32, rows: UInt64, point0: UInt64, toporient: UInt32, normal: UInt64,
                      offset_out: RealOut, nearzero_out: BoolOut) raises QhullFailure:
    """qh_sethyperplane_det: the hyperplane through dim points by determinants (dim 2..4)."""
    var offset = out_addr(offset_out)
    var nearzero = out_addr(nearzero_out)
    if dim == 2:
        set_coord(normal, 0, d_(rows, 1, 0, 1))
        set_coord(normal, 1, d_(rows, 0, 1, 0))
        normalize2(qh, normal, dim, toporient, 0, 0)
        store[Float64](offset, -(coord(point0, 0) * coord(normal, 0) + coord(point0, 1) * coord(normal, 1)))
        store[UInt32](nearzero, 0)
    elif dim == 3:
        set_coord(normal, 0, det2_(d_(rows, 2, 0, 1), d_(rows, 2, 0, 2), d_(rows, 1, 0, 1), d_(rows, 1, 0, 2)))
        set_coord(normal, 1, det2_(d_(rows, 1, 0, 0), d_(rows, 1, 0, 2), d_(rows, 2, 0, 0), d_(rows, 2, 0, 2)))
        set_coord(normal, 2, det2_(d_(rows, 2, 0, 0), d_(rows, 2, 0, 1), d_(rows, 1, 0, 0), d_(rows, 1, 0, 1)))
        normalize2(qh, normal, dim, toporient, 0, 0)
        var off = -(coord(point0, 0) * coord(normal, 0) + coord(point0, 1) * coord(normal, 1)
                    + coord(point0, 2) * coord(normal, 2))
        store[Float64](offset, off)
        var maxround = f64(qh, QH_DISTround)
        var i = Int(dim)
        while i > 0:
            i -= 1
            var point = row(rows, i)
            if point != point0:
                var dist = off + (coord(point, 0) * coord(normal, 0) + coord(point, 1) * coord(normal, 1)
                                  + coord(point, 2) * coord(normal, 2))
                if dist > maxround or dist < -maxround:
                    store[UInt32](nearzero, 1)
                    break
    elif dim == 4:
        set_coord(normal, 0, -det3_(d_(rows, 2, 0, 1), d_(rows, 2, 0, 2), d_(rows, 2, 0, 3),
                                    d_(rows, 1, 0, 1), d_(rows, 1, 0, 2), d_(rows, 1, 0, 3),
                                    d_(rows, 3, 0, 1), d_(rows, 3, 0, 2), d_(rows, 3, 0, 3)))
        set_coord(normal, 1, det3_(d_(rows, 2, 0, 0), d_(rows, 2, 0, 2), d_(rows, 2, 0, 3),
                                   d_(rows, 1, 0, 0), d_(rows, 1, 0, 2), d_(rows, 1, 0, 3),
                                   d_(rows, 3, 0, 0), d_(rows, 3, 0, 2), d_(rows, 3, 0, 3)))
        set_coord(normal, 2, -det3_(d_(rows, 2, 0, 0), d_(rows, 2, 0, 1), d_(rows, 2, 0, 3),
                                    d_(rows, 1, 0, 0), d_(rows, 1, 0, 1), d_(rows, 1, 0, 3),
                                    d_(rows, 3, 0, 0), d_(rows, 3, 0, 1), d_(rows, 3, 0, 3)))
        set_coord(normal, 3, det3_(d_(rows, 2, 0, 0), d_(rows, 2, 0, 1), d_(rows, 2, 0, 2),
                                   d_(rows, 1, 0, 0), d_(rows, 1, 0, 1), d_(rows, 1, 0, 2),
                                   d_(rows, 3, 0, 0), d_(rows, 3, 0, 1), d_(rows, 3, 0, 2)))
        normalize2(qh, normal, dim, toporient, 0, 0)
        var off = -(coord(point0, 0) * coord(normal, 0) + coord(point0, 1) * coord(normal, 1)
                    + coord(point0, 2) * coord(normal, 2) + coord(point0, 3) * coord(normal, 3))
        store[Float64](offset, off)
        var maxround = f64(qh, QH_DISTround)
        var i = Int(dim)
        while i > 0:
            i -= 1
            var point = row(rows, i)
            if point != point0:
                var dist = off + (coord(point, 0) * coord(normal, 0) + coord(point, 1) * coord(normal, 1)
                                  + coord(point, 2) * coord(normal, 2) + coord(point, 3) * coord(normal, 3))
                if dist > maxround or dist < -maxround:
                    store[UInt32](nearzero, 1)
                    break
    if load[UInt32](nearzero):
        zinc_(qh, Zminnorm)
        if i32(qh, QH_IStracing):
            fprintf(qh, 3, cptr(ferr(qh)), cformat("qh_sethyperplane_det: degenerate norm during p%d, use qh_sethyperplane_gauss "
                    "instead.\n"), Int32(furthest_id(qh)))


def sethyperplane_gauss(qh: UInt64, dim: Int32, rows: UInt64, point0: UInt64, toporient: UInt32, normal: UInt64,
                        offset_out: RealOut, nearzero_out: BoolOut) raises QhullFailure:
    """qh_sethyperplane_gauss: the hyperplane through dim points by Gaussian elimination."""
    var offset = out_addr(offset_out)
    var nearzero = out_addr(nearzero_out)
    var sign = Array[UInt32, 1](fill=toporient)
    var nearzero2 = Array[UInt32, 1](fill=0)
    gausselim(qh, rows, dim - 1, dim, out_ptr(sign), out_at[UInt32](nearzero))
    var k = Int(dim) - 1
    while k > 0:
        k -= 1
        if coord(row(rows, k), k) < 0:
            sign[0] ^= 1
    if load[UInt32](nearzero):
        zinc_(qh, Znearlysingular)
        if i32(qh, QH_IStracing):
            fprintf(qh, 4, cptr(ferr(qh)), cformat("qh_sethyperplane_gauss: nearly singular or axis parallel hyperplane during "
                    "p%d.\n"), Int32(furthest_id(qh)))
        backnormal(qh, rows, dim - 1, dim, sign[0], normal, out_ptr(nearzero2))
    else:
        backnormal(qh, rows, dim - 1, dim, sign[0], normal, out_ptr(nearzero2))
        if nearzero2[0]:
            zinc_(qh, Znearlysingular)
            if i32(qh, QH_IStracing):
                fprintf(qh, 5, cptr(ferr(qh)), cformat("qh_sethyperplane_gauss: singular or axis parallel hyperplane at "
                        "normalization during p%d.\n"), Int32(furthest_id(qh)))
    if nearzero2[0]:
        store[UInt32](nearzero, 1)
    normalize2(qh, normal, dim, 1, 0, 0)
    var off = -(coord(point0, 0) * coord(normal, 0))
    for j in range(1, Int(dim)):
        off -= coord(point0, j) * coord(normal, j)
    store[Float64](offset, off)


# --- poly2_r.c routines used by qh_findbest (abi/poly2_r.mojo exports them) ---

def findbestlower(qh: UInt64, upperfacet: UInt64, point: UInt64, bestdistp_out: RealOut,
                  numpart_out: IntOut) raises QhullFailure -> UInt64:
    """qh_findbestlower: best non-upperdelaunay, non-flipped neighbor of upperfacet (or of its nearest vertex)."""
    var bestdistp = out_addr(bestdistp_out)
    var numpart = out_addr(numpart_out)
    var bestfacet = UInt64(0)
    var bestdist = -REALmax / 2
    var dist = Array[Float64, 1](fill=0)
    var isoutside = Array[UInt32, 1](fill=0)
    zinc_(qh, Zbestlower)
    var np = first_(ptr(upperfacet, FACET_neighbors))
    while np and load[UInt64](np):
        var neighbor = load[UInt64](np)
        np += 8
        if flag(neighbor, FACET_upperdelaunay_BIT) or flag(neighbor, FACET_flipped_BIT):
            continue
        store[Int32](numpart, load[Int32](numpart) + 1)
        dist[0] = distplane_value(qh, point, neighbor)
        if dist[0] > bestdist:
            bestfacet = neighbor
            bestdist = dist[0]
    if not bestfacet:
        zinc_(qh, Zbestlowerv)
        var vertex = nearvertex(qh, upperfacet, point, out_ptr(dist))
        vertexneighbors(qh)
        np = first_(ptr(vertex, VERTEX_neighbors))
        while np and load[UInt64](np):
            var neighbor = load[UInt64](np)
            np += 8
            if flag(neighbor, FACET_upperdelaunay_BIT) or flag(neighbor, FACET_flipped_BIT):
                continue
            store[Int32](numpart, load[Int32](numpart) + 1)
            dist[0] = distplane_value(qh, point, neighbor)
            if dist[0] > bestdist:
                bestfacet = neighbor
                bestdist = dist[0]
    if not bestfacet:
        zinc_(qh, Zbestlowerall)
        zmax_(qh, Zbestloweralln, i32(qh, QH_num_facets))
        if i32(qh, QH_IStracing) >= 3:
            fprintf(qh, 3025, cptr(ferr(qh)), cformat("qh_findbestlower: all neighbors of facet %d are flipped or upper Delaunay.  Search all facets\n"), Int32(facet_id(upperfacet)))
        var best = Array[Float64, 1](fill=bestdist)
        bestfacet = findfacet_all(qh, point, 1, out_ptr(best), out_ptr(isoutside), numpart_out)
        bestdist = best[0]
    store[Float64](bestdistp, bestdist)
    if i32(qh, QH_IStracing) >= 3:
        fprintf(qh, 3015, cptr(ferr(qh)), cformat("qh_findbestlower: f%d dist %2.2g for f%d p%d\n"), Int32(facet_id(bestfacet)), Float64(bestdist), Int32(facet_id(upperfacet)), Int32(pointid(qh, point)))
    return bestfacet


def findfacet_all(qh: UInt64, point: UInt64, noupper: UInt32, bestdist_out: RealOut, isoutside_out: MaybeBool,
                  numpart_out: IntOut) raises QhullFailure -> UInt64:
    """qh_findfacet_all: exhaustive search for the first facet below point, else the nearest facet."""
    var bestdist = out_addr(bestdist_out)
    var isoutside = out_addr(isoutside_out)
    var bestfacet = UInt64(0)
    var dist: Float64 = 0
    var totpart: Int32 = 0
    store[Float64](bestdist, -REALmax)
    if isoutside:
        store[UInt32](isoutside, 0)
    var facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        if flag(facet, FACET_flipped_BIT) or not ptr(facet, FACET_normal) or flag(facet, FACET_visible_BIT):
            facet = ptr(facet, FACET_next)
            continue
        if noupper != 0 and flag(facet, FACET_upperdelaunay_BIT):
            facet = ptr(facet, FACET_next)
            continue
        totpart += 1
        dist = distplane_value(qh, point, facet)
        if dist > load[Float64](bestdist):
            store[Float64](bestdist, dist)
            bestfacet = facet
            if dist > f64(qh, QH_MINoutside):
                if isoutside:
                    store[UInt32](isoutside, 1)
                break
        facet = ptr(facet, FACET_next)
    store[Int32](out_addr(numpart_out), totpart)
    if i32(qh, QH_IStracing) >= 3:
        fprintf(qh, 3016, cptr(ferr(qh)), cformat("qh_findfacet_all: p%d, noupper? %d, f%d, dist %2.2g, isoutside %d, totpart %d\n"), Int32(pointid(qh, point)), Int32(noupper), Int32(getid_(bestfacet)), Float64(load[Float64](bestdist)), Int32(load[UInt32](isoutside) if isoutside else 0), Int32(totpart))
    return bestfacet


def nearvertex(qh: UInt64, facet: UInt64, point: UInt64, bestdistp_out: RealOut) raises QhullFailure -> UInt64:
    """qh_nearvertex: the vertex of facet (or of its tricoplanar siblings) nearest to point."""
    var bestdist = REALmax
    var bestvertex = UInt64(0)
    var dim = i32(qh, QH_hull_dim)
    if is_true(qh, QH_DELAUNAY):
        dim -= 1
    var vertices = Array[UInt64, 1](fill=0)
    if flag(facet, FACET_tricoplanar_BIT):
        if not is_true(qh, QH_VERTEXneighbors) or not ptr(facet, FACET_center):
            fprintf(qh, 6158, cptr(ferr(qh)), cformat("qhull internal error (qh_nearvertex): qh.VERTEXneighbors and facet->center required for tricoplanar facets\n"))
            errexit(qh, qh_ERRqhull, facet, 0)
        vertices[0] = set_temp(qh, i32(qh, QH_TEMPsize))
        var apex = elem(ptr(facet, FACET_vertices), 0)
        var center = ptr(facet, FACET_center)
        var np = first_(ptr(apex, VERTEX_neighbors))
        while np and load[UInt64](np):
            var neighbor = load[UInt64](np)
            np += 8
            if ptr(neighbor, FACET_center) == center:
                var vp = first_(ptr(neighbor, FACET_vertices))
                while vp and load[UInt64](vp):
                    set_append(qh, out_ptr(vertices), load[UInt64](vp))
                    vp += 8
    else:
        vertices[0] = ptr(facet, FACET_vertices)
    var vp = first_(vertices[0])
    while vp and load[UInt64](vp):
        var vertex = load[UInt64](vp)
        vp += 8
        var dist = pointdist(ptr(vertex, VERTEX_point), point, -dim)
        if dist < bestdist:
            bestdist = dist
            bestvertex = vertex
    if flag(facet, FACET_tricoplanar_BIT):
        set_tempfree(qh, out_ptr(vertices))
    var bestdistp = out_addr(bestdistp_out)
    store[Float64](bestdistp, sqrt(bestdist))
    if not bestvertex:
        fprintf(qh, 6261, cptr(ferr(qh)), cformat("qhull internal error (qh_nearvertex): did not find bestvertex for f%d p%d\n"), Int32(facet_id(facet)), Int32(pointid(qh, point)))
        errexit(qh, qh_ERRqhull, facet, 0)
    if i32(qh, QH_IStracing) >= 3:
        fprintf(qh, 3019, cptr(ferr(qh)), cformat("qh_nearvertex: v%d dist %2.2g for f%d p%d\n"), Int32(u32(bestvertex, VERTEX_id)), Float64(load[Float64](bestdistp)), Int32(facet_id(facet)), Int32(pointid(qh, point)))
    return bestvertex


def vertexneighbors(qh: UInt64) raises QhullFailure:
    """qh_vertexneighbors: the neighboring facets of each vertex (nop if qh.VERTEXneighbors)."""
    if is_true(qh, QH_VERTEXneighbors):
        return
    if i32(qh, QH_IStracing) >= 1:
        fprintf(qh, 1035, cptr(ferr(qh)), cformat("qh_vertexneighbors: determining neighboring facets for each vertex\n"))
    set_u32(qh, QH_vertex_visit, u32(qh, QH_vertex_visit) + 1)
    var facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        if flag(facet, FACET_visible_BIT):
            facet = ptr(facet, FACET_next)
            continue
        var vp = first_(ptr(facet, FACET_vertices))
        while vp and load[UInt64](vp):
            var vertex = load[UInt64](vp)
            vp += 8
            if u32(vertex, VERTEX_visitid) != u32(qh, QH_vertex_visit):
                set_u32(vertex, VERTEX_visitid, u32(qh, QH_vertex_visit))
                set_ptr(vertex, VERTEX_neighbors, set_new(qh, i32(qh, QH_hull_dim)))
            set_append(qh, out_at[UInt64](vertex + UInt64(VERTEX_neighbors)), facet)
        facet = ptr(facet, FACET_next)
    set_u32(qh, QH_VERTEXneighbors, 1)

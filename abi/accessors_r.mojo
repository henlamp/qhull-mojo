# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull accessors_r.c: qhT allocation and the field getters and setters."""
from std.ffi import external_call
from qhull import f64, i32, ptr, qh_free, qh_malloc, set_u32, u32
from qhull_layout import *

@export("qh_alloc_qh")
def qh_alloc_qh(errfile: UInt64) abi("C") -> UInt64:
    var qh = qh_malloc(UInt64(QH_SIZE))
    external_call["qh_lib_check", NoneType](QHULL_REENTRANT, Int32(QH_SIZE), Int32(VERTEX_SIZE), Int32(RIDGE_SIZE),
                                            Int32(FACET_SIZE), Int32(SET_SIZE), Int32(QHMEM_SIZE))
    if qh:
        external_call["qh_zero", NoneType](qh, errfile)
    return qh


@export("qh_free_qh")
def qh_free_qh(qh: UInt64) abi("C"):
    qh_free(qh)


@export("qh_get_facet_list")
def qh_get_facet_list(qh: UInt64) abi("C") -> UInt64:
    return ptr(qh, QH_facet_list)


@export("qh_get_first_point")
def qh_get_first_point(qh: UInt64) abi("C") -> UInt64:
    return ptr(qh, QH_first_point)


@export("qh_get_hull_dim")
def qh_get_hull_dim(qh: UInt64) abi("C") -> Int32:
    return i32(qh, QH_hull_dim)


@export("qh_get_num_facets")
def qh_get_num_facets(qh: UInt64) abi("C") -> Int32:
    return i32(qh, QH_num_facets)


@export("qh_get_num_points")
def qh_get_num_points(qh: UInt64) abi("C") -> Int32:
    return i32(qh, QH_num_points)


@export("qh_get_num_vertices")
def qh_get_num_vertices(qh: UInt64) abi("C") -> Int32:
    return i32(qh, QH_num_vertices)


@export("qh_get_vertex_list")
def qh_get_vertex_list(qh: UInt64) abi("C") -> UInt64:
    return ptr(qh, QH_vertex_list)


@export("qh_get_totarea")
def qh_get_totarea(qh: UInt64) abi("C") -> Float64:
    return f64(qh, QH_totarea)


@export("qh_get_totvol")
def qh_get_totvol(qh: UInt64) abi("C") -> Float64:
    return f64(qh, QH_totvol)


@export("qh_get_hasAreaVolume")
def qh_get_hasAreaVolume(qh: UInt64) abi("C") -> UInt32:
    return u32(qh, QH_hasAreaVolume)


@export("qh_set_hasAreaVolume")
def qh_set_hasAreaVolume(qh: UInt64, val: UInt32) abi("C"):
    set_u32(qh, QH_hasAreaVolume, val)


@export("qh_get_hasTriangulation")
def qh_get_hasTriangulation(qh: UInt64) abi("C") -> UInt32:
    return u32(qh, QH_hasTriangulation)


@export("qh_set_hasTriangulation")
def qh_set_hasTriangulation(qh: UInt64, val: UInt32) abi("C"):
    set_u32(qh, QH_hasTriangulation, val)


@export("qh_get_num_good")
def qh_get_num_good(qh: UInt64) abi("C") -> Int32:
    return i32(qh, QH_num_good)


@export("qh_get_del_vertices")
def qh_get_del_vertices(qh: UInt64) abi("C") -> UInt64:
    return ptr(qh, QH_del_vertices)


@export("qh_get_input_dim")
def qh_get_input_dim(qh: UInt64) abi("C") -> Int32:
    return i32(qh, QH_input_dim)


@export("qh_get_DELAUNAY")
def qh_get_DELAUNAY(qh: UInt64) abi("C") -> UInt32:
    return u32(qh, QH_DELAUNAY)


@export("qh_get_SCALElast")
def qh_get_SCALElast(qh: UInt64) abi("C") -> UInt32:
    return u32(qh, QH_SCALElast)


@export("qh_get_KEEPcoplanar")
def qh_get_KEEPcoplanar(qh: UInt64) abi("C") -> UInt32:
    return u32(qh, QH_KEEPcoplanar)


@export("qh_get_MERGEexact")
def qh_get_MERGEexact(qh: UInt64) abi("C") -> UInt32:
    return u32(qh, QH_MERGEexact)


@export("qh_get_NOerrexit")
def qh_get_NOerrexit(qh: UInt64) abi("C") -> UInt32:
    return u32(qh, QH_NOerrexit)


@export("qh_get_PROJECTdelaunay")
def qh_get_PROJECTdelaunay(qh: UInt64) abi("C") -> UInt32:
    return u32(qh, QH_PROJECTdelaunay)


@export("qh_get_ATinfinity")
def qh_get_ATinfinity(qh: UInt64) abi("C") -> UInt32:
    return u32(qh, QH_ATinfinity)


@export("qh_get_UPPERdelaunay")
def qh_get_UPPERdelaunay(qh: UInt64) abi("C") -> UInt32:
    return u32(qh, QH_UPPERdelaunay)


@export("qh_get_normal_size")
def qh_get_normal_size(qh: UInt64) abi("C") -> Int32:
    return i32(qh, QH_normal_size)


@export("qh_get_num_visible")
def qh_get_num_visible(qh: UInt64) abi("C") -> Int32:
    return i32(qh, QH_num_visible)


@export("qh_get_center_size")
def qh_get_center_size(qh: UInt64) abi("C") -> Int32:
    return i32(qh, QH_center_size)


@export("qh_get_qhull_command")
def qh_get_qhull_command(qh: UInt64) abi("C") -> UInt64:
    return ptr(qh, QH_qhull_command)


@export("qh_get_facet_tail")
def qh_get_facet_tail(qh: UInt64) abi("C") -> UInt64:
    return ptr(qh, QH_facet_tail)


@export("qh_get_vertex_tail")
def qh_get_vertex_tail(qh: UInt64) abi("C") -> UInt64:
    return ptr(qh, QH_vertex_tail)


@export("qh_get_facet_id")
def qh_get_facet_id(qh: UInt64) abi("C") -> UInt32:
    return u32(qh, QH_facet_id)


@export("qh_get_visit_id")
def qh_get_visit_id(qh: UInt64) abi("C") -> UInt32:
    return u32(qh, QH_visit_id)


@export("qh_get_vertex_visit")
def qh_get_vertex_visit(qh: UInt64) abi("C") -> UInt32:
    return u32(qh, QH_vertex_visit)


@export("qh_get_input_points")
def qh_get_input_points(qh: UInt64) abi("C") -> UInt64:
    return ptr(qh, QH_input_points)


@export("qh_get_feasible_point")
def qh_get_feasible_point(qh: UInt64) abi("C") -> UInt64:
    return ptr(qh, QH_feasible_point)


@export("qh_get_last_low")
def qh_get_last_low(qh: UInt64) abi("C") -> Float64:
    return f64(qh, QH_last_low)


@export("qh_get_last_high")
def qh_get_last_high(qh: UInt64) abi("C") -> Float64:
    return f64(qh, QH_last_high)


@export("qh_get_last_newhigh")
def qh_get_last_newhigh(qh: UInt64) abi("C") -> Float64:
    return f64(qh, QH_last_newhigh)


@export("qh_get_max_outside")
def qh_get_max_outside(qh: UInt64) abi("C") -> Float64:
    return f64(qh, QH_max_outside)


@export("qh_get_MINoutside")
def qh_get_MINoutside(qh: UInt64) abi("C") -> Float64:
    return f64(qh, QH_MINoutside)


@export("qh_get_DISTround")
def qh_get_DISTround(qh: UInt64) abi("C") -> Float64:
    return f64(qh, QH_DISTround)


@export("qh_get_other_points")
def qh_get_other_points(qh: UInt64) abi("C") -> UInt64:
    return ptr(qh, QH_other_points)

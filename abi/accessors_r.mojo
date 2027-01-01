# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull accessors_r.c: qhT allocation and the field getters and setters."""
from std.ffi import external_call
from qhull import qh_free, qh_malloc
from qhull_layout import *
from refs import Ref, Set
from structs import Facet, QhT, Vertex

@export("qh_alloc_qh")
def qh_alloc_qh(errfile: Ref[NoneType]) abi("C") -> Ref[QhT]:
    var qh = qh_malloc[QhT](UInt64(QH_SIZE))
    external_call["qh_lib_check", NoneType](QHULL_REENTRANT, Int32(QH_SIZE), Int32(VERTEX_SIZE), Int32(RIDGE_SIZE),
                                            Int32(FACET_SIZE), Int32(SET_SIZE), Int32(QHMEM_SIZE))
    if qh:
        external_call["qh_zero", NoneType](qh, errfile)
    return qh


@export("qh_free_qh")
def qh_free_qh(qh: Ref[QhT]) abi("C"):
    qh_free(qh)


@export("qh_get_facet_list")
def qh_get_facet_list(qh: Ref[QhT]) abi("C") -> Ref[Facet]:
    return qh[].facet_list


@export("qh_get_first_point")
def qh_get_first_point(qh: Ref[QhT]) abi("C") -> Ref[Float64]:
    return qh[].first_point


@export("qh_get_hull_dim")
def qh_get_hull_dim(qh: Ref[QhT]) abi("C") -> Int32:
    return qh[].hull_dim


@export("qh_get_num_facets")
def qh_get_num_facets(qh: Ref[QhT]) abi("C") -> Int32:
    return qh[].num_facets


@export("qh_get_num_points")
def qh_get_num_points(qh: Ref[QhT]) abi("C") -> Int32:
    return qh[].num_points


@export("qh_get_num_vertices")
def qh_get_num_vertices(qh: Ref[QhT]) abi("C") -> Int32:
    return qh[].num_vertices


@export("qh_get_vertex_list")
def qh_get_vertex_list(qh: Ref[QhT]) abi("C") -> Ref[Vertex]:
    return qh[].vertex_list


@export("qh_get_totarea")
def qh_get_totarea(qh: Ref[QhT]) abi("C") -> Float64:
    return qh[].totarea


@export("qh_get_totvol")
def qh_get_totvol(qh: Ref[QhT]) abi("C") -> Float64:
    return qh[].totvol


@export("qh_get_hasAreaVolume")
def qh_get_hasAreaVolume(qh: Ref[QhT]) abi("C") -> UInt32:
    return qh[].hasAreaVolume.value


@export("qh_set_hasAreaVolume")
def qh_set_hasAreaVolume(qh: Ref[QhT], val: UInt32) abi("C"):
    qh[].hasAreaVolume = val != 0


@export("qh_get_hasTriangulation")
def qh_get_hasTriangulation(qh: Ref[QhT]) abi("C") -> UInt32:
    return qh[].hasTriangulation.value


@export("qh_set_hasTriangulation")
def qh_set_hasTriangulation(qh: Ref[QhT], val: UInt32) abi("C"):
    qh[].hasTriangulation = val != 0


@export("qh_get_num_good")
def qh_get_num_good(qh: Ref[QhT]) abi("C") -> Int32:
    return qh[].num_good


@export("qh_get_del_vertices")
def qh_get_del_vertices(qh: Ref[QhT]) abi("C") -> Set[Vertex]:
    return qh[].del_vertices


@export("qh_get_input_dim")
def qh_get_input_dim(qh: Ref[QhT]) abi("C") -> Int32:
    return qh[].input_dim


@export("qh_get_DELAUNAY")
def qh_get_DELAUNAY(qh: Ref[QhT]) abi("C") -> UInt32:
    return qh[].DELAUNAY.value


@export("qh_get_SCALElast")
def qh_get_SCALElast(qh: Ref[QhT]) abi("C") -> UInt32:
    return qh[].SCALElast.value


@export("qh_get_KEEPcoplanar")
def qh_get_KEEPcoplanar(qh: Ref[QhT]) abi("C") -> UInt32:
    return qh[].KEEPcoplanar.value


@export("qh_get_MERGEexact")
def qh_get_MERGEexact(qh: Ref[QhT]) abi("C") -> UInt32:
    return qh[].MERGEexact.value


@export("qh_get_NOerrexit")
def qh_get_NOerrexit(qh: Ref[QhT]) abi("C") -> UInt32:
    return qh[].NOerrexit.value


@export("qh_get_PROJECTdelaunay")
def qh_get_PROJECTdelaunay(qh: Ref[QhT]) abi("C") -> UInt32:
    return qh[].PROJECTdelaunay.value


@export("qh_get_ATinfinity")
def qh_get_ATinfinity(qh: Ref[QhT]) abi("C") -> UInt32:
    return qh[].ATinfinity.value


@export("qh_get_UPPERdelaunay")
def qh_get_UPPERdelaunay(qh: Ref[QhT]) abi("C") -> UInt32:
    return qh[].UPPERdelaunay.value


@export("qh_get_normal_size")
def qh_get_normal_size(qh: Ref[QhT]) abi("C") -> Int32:
    return qh[].normal_size


@export("qh_get_num_visible")
def qh_get_num_visible(qh: Ref[QhT]) abi("C") -> Int32:
    return qh[].num_visible


@export("qh_get_center_size")
def qh_get_center_size(qh: Ref[QhT]) abi("C") -> Int32:
    return qh[].center_size


@export("qh_get_qhull_command")
def qh_get_qhull_command(qh: Ref[QhT]) abi("C") -> Ref[UInt8]:
    return Ref(to=qh[].qhull_command[0])


@export("qh_get_facet_tail")
def qh_get_facet_tail(qh: Ref[QhT]) abi("C") -> Ref[Facet]:
    return qh[].facet_tail


@export("qh_get_vertex_tail")
def qh_get_vertex_tail(qh: Ref[QhT]) abi("C") -> Ref[Vertex]:
    return qh[].vertex_tail


@export("qh_get_facet_id")
def qh_get_facet_id(qh: Ref[QhT]) abi("C") -> UInt32:
    return qh[].facet_id


@export("qh_get_visit_id")
def qh_get_visit_id(qh: Ref[QhT]) abi("C") -> UInt32:
    return qh[].visit_id


@export("qh_get_vertex_visit")
def qh_get_vertex_visit(qh: Ref[QhT]) abi("C") -> UInt32:
    return qh[].vertex_visit


@export("qh_get_input_points")
def qh_get_input_points(qh: Ref[QhT]) abi("C") -> Ref[Float64]:
    return qh[].input_points


@export("qh_get_feasible_point")
def qh_get_feasible_point(qh: Ref[QhT]) abi("C") -> Ref[Float64]:
    return qh[].feasible_point


@export("qh_get_last_low")
def qh_get_last_low(qh: Ref[QhT]) abi("C") -> Float64:
    return qh[].last_low


@export("qh_get_last_high")
def qh_get_last_high(qh: Ref[QhT]) abi("C") -> Float64:
    return qh[].last_high


@export("qh_get_last_newhigh")
def qh_get_last_newhigh(qh: Ref[QhT]) abi("C") -> Float64:
    return qh[].last_newhigh


@export("qh_get_max_outside")
def qh_get_max_outside(qh: Ref[QhT]) abi("C") -> Float64:
    return qh[].max_outside


@export("qh_get_MINoutside")
def qh_get_MINoutside(qh: Ref[QhT]) abi("C") -> Float64:
    return qh[].MINoutside


@export("qh_get_DISTround")
def qh_get_DISTround(qh: Ref[QhT]) abi("C") -> Float64:
    return qh[].DISTround


@export("qh_get_other_points")
def qh_get_other_points(qh: Ref[QhT]) abi("C") -> Set[Float64]:
    return qh[].other_points

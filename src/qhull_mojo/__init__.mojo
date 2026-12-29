# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
from std.ffi import external_call
from std.collections import List, Array

comptime _MAX_WORKERS = 64

struct Hull(Movable):
    var vertex_indices: List[Int32]
    var facet_indices: List[Int32]
    var dimension: Int
    var facet_count: Int
    var area: Float64
    var volume: Float64

    def __init__(out self, dimension: Int):
        self.vertex_indices = List[Int32]()
        self.facet_indices = List[Int32]()
        self.dimension = dimension
        self.facet_count = 0
        self.area = 0
        self.volume = 0


struct _Owner(Movable):
    var handle: UInt64

    def __init__(out self, handle: UInt64):
        self.handle = handle

    def __deinit__(deinit self):
        external_call["qhm_free", NoneType](self.handle)


def _point_count(points: List[Float64], dimension: Int) raises -> Int32:
    if dimension < 2 or dimension > 32 or len(points) % dimension != 0:
        raise Error("Invalid point dimension or coordinate count")
    var count = len(points) // dimension
    if count <= dimension or len(points) > 2147483647:
        raise Error("Invalid point count")
    return Int32(count)


def _decode_hull(handle: UInt64, dimension: Int) -> Hull:
    var owner = _Owner(handle)
    var result = Hull(dimension)
    var vertices = Int(external_call["qhm_vertices", Int32](owner.handle))
    result.facet_count = Int(external_call["qhm_facets", Int32](owner.handle))
    result.area = external_call["qhm_area", Float64](owner.handle)
    result.volume = external_call["qhm_volume", Float64](owner.handle)
    result.vertex_indices = List[Int32](length=vertices, fill=0)
    result.facet_indices = List[Int32](length=result.facet_count * dimension, fill=0)
    external_call["qhm_copy_indices", NoneType](owner.handle, result.vertex_indices.unsafe_ptr(),
                                                result.facet_indices.unsafe_ptr())
    _ = owner.handle
    return result^


def _compute_hull[reuse: Bool](points: List[Float64], dimension: Int, workspace: UInt64 = 0) raises -> Hull:
    var count = _point_count(points, dimension)
    var status = Array[Int32, 1](fill=0)
    var handle: UInt64
    comptime if reuse:
        handle = external_call["qhm_workspace_compute", UInt64](
            workspace, points.unsafe_ptr(), count, Int32(dimension), status.unsafe_ptr()
        )
    else:
        handle = external_call["qhm_compute", UInt64](
            points.unsafe_ptr(), count, Int32(dimension), status.unsafe_ptr()
        )
    if not handle:
        raise Error("Qhull failed with status " + String(status[0]))
    return _decode_hull(handle, dimension)


def convex_hull(points: List[Float64], dimension: Int) raises -> Hull:
    """Compute a simplicial convex hull. Indices refer to the original points."""
    return _compute_hull[False](points, dimension)


struct HullWorkspace(Movable):
    """Reusable scratch storage for consecutive hull computations."""
    var _handle: UInt64

    def __init__(out self) raises:
        var handle = external_call["qhm_workspace_create", UInt64]()
        if not handle:
            raise Error("Qhull workspace allocation failed")
        self._handle = handle

    def __deinit__(deinit self):
        external_call["qhm_workspace_free", NoneType](self._handle)

    def convex_hull(mut self, points: List[Float64], dimension: Int) raises -> Hull:
        return _compute_hull[True](points, dimension, self._handle)

    def hull_inradius(mut self, points: List[Float64], dimension: Int) raises -> Float64:
        """Largest inscribed ball radius centered at the origin, or 0 if outside/on boundary."""
        return _compute_inradius[True](points, dimension, UInt64(0), self._handle)

    def hull_inradius(
        mut self, points: List[Float64], dimension: Int, center: List[Float64]
    ) raises -> Float64:
        """Largest inscribed ball radius centered at `center`, or 0 if outside/on boundary."""
        if len(center) != dimension:
            raise Error("Invalid center dimension")
        return _compute_inradius[True](
            points, dimension, UInt64(Int(center.unsafe_ptr())), self._handle
        )


struct _BatchOwners(Movable):
    var handles: List[UInt64]

    def __init__(out self, count: Int):
        self.handles = List[UInt64](length=count, fill=0)

    def __deinit__(deinit self):
        for handle in self.handles:
            if handle:
                external_call["qhm_free", NoneType](handle)


def convex_hulls(clouds: List[List[Float64]], dimension: Int, workers: Int = 1) raises -> List[Hull]:
    """Compute independent hulls in input order with one workspace per worker."""
    if dimension < 2 or dimension > 32 or workers < 1 or workers > _MAX_WORKERS:
        raise Error("Invalid dimension or worker count")
    var count = len(clouds)
    if count == 0:
        return List[Hull]()
    var addresses = List[UInt64](capacity=count)
    var counts = List[Int32](capacity=count)
    for i in range(count):
        counts.append(_point_count(clouds[i], dimension))
        addresses.append(UInt64(Int(clouds[i].unsafe_ptr())))
    var owners = _BatchOwners(count)
    var statuses = List[Int32](length=count, fill=0)
    external_call["qhm_batch_compute", NoneType](addresses.unsafe_ptr(), counts.unsafe_ptr(),
        owners.handles.unsafe_ptr(), statuses.unsafe_ptr(), Int32(dimension), count, workers)
    var hulls = List[Hull](capacity=count)
    for i in range(count):
        var handle = owners.handles[i]
        if not handle:
            raise Error("Qhull failed at cloud " + String(i) + " with status " + String(statuses[i]))
        owners.handles[i] = 0
        hulls.append(_decode_hull(handle, dimension))
    return hulls^


struct HalfspaceIntersection(Movable):
    """Vertices of a bounded halfspace intersection in flat row-major order."""

    var intersections: List[Float64]
    var dimension: Int
    var count: Int

    def __init__(out self, dimension: Int, count: Int, var intersections: List[Float64]):
        self.intersections = intersections^
        self.dimension = dimension
        self.count = count


struct _HalfspaceOwner(Movable):
    var handle: UInt64

    def __init__(out self, handle: UInt64):
        self.handle = handle

    def __deinit__(deinit self):
        external_call["qhm_halfspace_free", NoneType](self.handle)


def halfspace_intersection(
    halfspaces: List[Float64], interior_point: List[Float64], dimension: Int
) raises -> HalfspaceIntersection:
    """Intersect halfspaces `a . x + b <= 0` about a strictly feasible interior point.

    `halfspaces` holds `count * (dimension + 1)` flat Float64 rows `[a_0, ..., a_{d-1}, b]`.
    Raises if `interior_point` is not strictly interior or if the intersection is unbounded.
    """
    var stride = dimension + 1
    if dimension < 2 or dimension > 32 or len(interior_point) != dimension:
        raise Error("Invalid halfspace dimension or interior point")
    if len(halfspaces) % stride != 0:
        raise Error("Invalid halfspace coordinate count")
    var count = len(halfspaces) // stride
    if count <= dimension or len(halfspaces) > 2147483647:
        raise Error("Invalid halfspace count")
    var status = Array[Int32, 1](fill=0)
    var handle = external_call["qhm_halfspace_compute", UInt64](
        halfspaces.unsafe_ptr(),
        Int32(count),
        Int32(dimension),
        interior_point.unsafe_ptr(),
        status.unsafe_ptr(),
    )
    if not handle:
        raise Error("Qhull halfspace intersection failed with status " + String(status[0]))
    var owner = _HalfspaceOwner(handle)
    var vertex_count = Int(external_call["qhm_halfspace_count", Int32](owner.handle))
    var coords = List[Float64](length=vertex_count * dimension, fill=0.0)
    external_call["qhm_halfspace_copy", NoneType](owner.handle, coords.unsafe_ptr())
    _ = owner.handle
    return HalfspaceIntersection(dimension, vertex_count, coords^)


def _compute_inradius[
    reuse: Bool
](points: List[Float64], dimension: Int, center: UInt64, workspace: UInt64 = 0) raises -> Float64:
    var count = _point_count(points, dimension)
    var status = Array[Int32, 1](fill=0)
    var radius: Float64
    comptime if reuse:
        radius = external_call["qhm_workspace_inradius", Float64](
            workspace, points.unsafe_ptr(), count, Int32(dimension), center, status.unsafe_ptr()
        )
    else:
        radius = external_call["qhm_inradius", Float64](
            points.unsafe_ptr(), count, Int32(dimension), center, status.unsafe_ptr()
        )
    if status[0] != 0:
        raise Error("Qhull inradius failed with status " + String(status[0]))
    return radius


def hull_inradius(points: List[Float64], dimension: Int) raises -> Float64:
    """Largest inscribed ball radius of the convex hull centered at the origin.

    Returns 0.0 when the origin lies on the boundary or outside the convex hull
    (exact Ferrari-Canny Q1 / epsilon grasp-quality metric for wrench hulls).
    """
    return _compute_inradius[False](points, dimension, UInt64(0))


def hull_inradius(
    points: List[Float64], dimension: Int, center: List[Float64]
) raises -> Float64:
    """Largest inscribed ball radius of the convex hull centered at `center`.

    Returns 0.0 when `center` lies on the boundary or outside the convex hull.
    """
    if len(center) != dimension:
        raise Error("Invalid center dimension")
    return _compute_inradius[False](points, dimension, UInt64(Int(center.unsafe_ptr())))

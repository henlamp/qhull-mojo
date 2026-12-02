# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull invocation and error handling (user_r.c).

Native errors unwind to the invocation boundary; external C callers retain
their own jump buffer.
"""
from cstdio import cptr, cformat, stderr_file, VERSION
from qhull_errors import QhullFailure, NATIVE_CLEANUP_BOUNDARY
from build_mode import CALLBACKS
from std.collections import Array
from std.ffi import external_call
from raw import load, store
from qhull import *
from qhull_layout import *
from qhull_libqhull import printsummary, qhull
from qhull_geom import distplane_value, ferr, point_id
from qhull_geom2 import sethalfspace_all
from qhull_global import init_B, initflags, initqhull_start, option
from qhull_mem import mem_check, mem_init, mem_statistics
from qhull_set import set_size
from qhull_stat import allstatistics, collectstatistics, printstatistics, printstats, zval_, zinc_
from qhull_poly2 import check_output, check_points, checklists
from qhull_io import prepare_output, printafacet, printbegin, printend, printfacet, printneighborhood, \
    printpointid, printridge, printvertex, printvertexlist, produce_output, setfeasible

comptime qh_ALL: UInt32 = 1
comptime new_qhull_continue: Int32 = -1


@inline(.always)
def addr(qh: UInt64, offset: Int) -> Int64:
    return Int64(qh + UInt64(offset))


def user_memsizes(qh: UInt64):
    """qh_user_memsizes: no user-defined memory sizes."""
    pass


def new_qhull(qh: UInt64, dim: Int32, numpoints: Int32, points: UInt64, ismalloc: UInt32,
              command: UInt64, outfile: UInt64, errfile: UInt64) -> Int32:
    try:
        var begin = new_qhull_begin(qh, dim, numpoints, points, command, outfile, errfile)
        if begin != new_qhull_continue:
            return begin
        comptime if CALLBACKS:
            var code = external_call["qhm_compat_run", Int32](qh, dim, numpoints, points, ismalloc, command, outfile)
            return new_qhull_end(qh, code)
        else:
            new_qhull_run(qh, dim, numpoints, points, ismalloc, command, outfile)
            return new_qhull_end(qh, 0)
    except failure:
        return new_qhull_end(qh, failure.code)


def new_qhull_begin(qh: UInt64, dim: Int32, numpoints: Int32, points: UInt64, qhull_cmd: UInt64, outfile: UInt64,
                    errfile_in: UInt64) raises QhullFailure -> Int32:
    """Initialize the invocation and return a status or the continue marker."""
    var errfile = errfile_in
    if not errfile:
        errfile = stderr_file()
    if not ptr(qh, QHMEM_FERR):
        mem_init(qh, errfile)
    else:
        mem_check(qh)
    if (external_call["strncmp", Int32](qhull_cmd, cstr("qhull "), UInt64(6))
            and external_call["strcmp", Int32](qhull_cmd, cstr("qhull")) != 0):
        fprintf(qh, 6186, cptr(errfile), cformat("qhull error (qh_new_qhull): start qhull_cmd argument with \"qhull \" or set to \"qhull\"\n"))
        return qh_ERRinput
    initqhull_start(qh, 0, outfile, errfile)
    if numpoints == 0 and points == 0:
        if i32(qh, QH_IStracing) >= 1:
            fprintf(qh, 1047, cptr(ferr(qh)), cformat("qh_new_qhull: initialize Qhull\n"))
        return 0
    if i32(qh, QH_IStracing) >= 1:
        fprintf(qh, 1044, cptr(ferr(qh)), cformat("qh_new_qhull: build new Qhull for %d %d-d points with %s\n"), Int32(numpoints), Int32(dim), cptr(qhull_cmd))
    return new_qhull_continue


def new_qhull_run(qh: UInt64, dim: Int32, numpoints: Int32, points: UInt64, ismalloc: UInt32, qhull_cmd: UInt64,
                  outfile: UInt64) raises QhullFailure:
    """Construct and prepare the requested hull."""
    set_u32(qh, QH_NOerrexit, 0)
    initflags(qh, qhull_cmd)
    if u32(qh, QH_DELAUNAY):
        set_u32(qh, QH_PROJECTdelaunay, 1)
    var hulldim: Int32
    var new_points: UInt64
    var new_ismalloc: UInt32
    if u32(qh, QH_HALFspace):
        hulldim = dim - 1
        setfeasible(qh, hulldim)
        new_points = sethalfspace_all(qh, dim, numpoints, points, ptr(qh, QH_feasible_point))
        new_ismalloc = 1
        if ismalloc:
            qh_free(points)
    else:
        hulldim = dim
        new_points = points
        new_ismalloc = ismalloc
    init_B(qh, new_points, numpoints, hulldim, new_ismalloc)
    qhull(qh)
    check_output(qh)
    if outfile:
        produce_output(qh)
    else:
        prepare_output(qh)
    if (u32(qh, QH_VERIFYoutput) and not u32(qh, QH_FORCEoutput) and not i32(qh, QH_STOPadd)
            and not i32(qh, QH_STOPcone) and not i32(qh, QH_STOPpoint)):
        check_points(qh)


def new_qhull_end(qh: UInt64, exitcode: Int32) -> Int32:
    """Restore the error-boundary state and return the status."""
    set_u32(qh, QH_NOerrexit, 1)
    return exitcode


def errexit_buffer(qh: UInt64) -> UInt64:
    """Address of the caller's C error boundary."""
    return qh + UInt64(QH_errexit)


def errexit_impl(qh: UInt64, exitcode_in: Int32, facet: UInt64, ridge: UInt64) raises QhullFailure:
    """Report the error and raise the native failure or exit the program."""
    if u32(qh, QH_NOerrexit) == NATIVE_CLEANUP_BOUNDARY:
        # Do not traverse partially released geometry to print diagnostics.
        raise QhullFailure(exitcode_in if exitcode_in else qh_ERRother, False, errexit_buffer(qh))
    var exitcode = exitcode_in
    set_ptr(qh, QH_tracefacet, 0)
    set_ptr(qh, QH_traceridge, 0)
    set_ptr(qh, QH_tracevertex, 0)
    if u32(qh, QH_ERREXITcalled):
        fprintf(qh, 8126, cptr(ferr(qh)), cformat("\nqhull error while handling previous error in qh_errexit.  Exit program\n"))
        qh_exit(qh_ERRother)
    set_u32(qh, QH_ERREXITcalled, 1)
    if not u32(qh, QH_QHULLfinished):
        var clock = UInt64(external_call["clock", Int64]())
        store[UInt64](qh + UInt64(QH_hulltime), clock - load[UInt64](qh + UInt64(QH_hulltime)))
    errprint(qh, cstr("ERRONEOUS"), facet, 0, ridge, 0)
    option(qh, cstr("_maxoutside"), out_at[Int32](0), out_at[Float64](qh + UInt64(QH_MAXoutside)))
    fprintf(qh, 8127, cptr(ferr(qh)), cformat("\nWhile executing: %s | %s\n"), cptr(addr(qh, QH_rbox_command)), cptr(addr(qh, QH_qhull_command)))
    fprintf(qh, 8128, cptr(ferr(qh)), cformat("Options selected for Qhull %s:\n%s\n"), cformat(VERSION), cptr(addr(qh, QH_qhull_options)))
    if i32(qh, QH_furthest_id) >= 0:
        fprintf(qh, 8129, cptr(ferr(qh)), cformat("Last point added to hull was p%d."), Int32(i32(qh, QH_furthest_id)))
        if zval_(qh, Ztotmerge):
            fprintf(qh, 8130, cptr(ferr(qh)), cformat("  Last merge was #%d."), Int32(zval_(qh, Ztotmerge)))
        if u32(qh, QH_QHULLfinished):
            fprintf(qh, 8131, cptr(ferr(qh)), cformat("\nQhull has finished constructing the hull."))
        elif u32(qh, QH_POSTmerging):
            fprintf(qh, 8132, cptr(ferr(qh)), cformat("\nQhull has started post-merging."))
        fprintf(qh, 8133, cptr(ferr(qh)), cformat("\n"))
    if u32(qh, QH_FORCEoutput) and (u32(qh, QH_QHULLfinished) or (not facet and not ridge)):
        produce_output(qh)
    elif exitcode != qh_ERRinput:
        if exitcode != qh_ERRsingular and zval_(qh, Zsetplane) > i32(qh, QH_hull_dim) + 1:
            fprintf(qh, 8134, cptr(ferr(qh)), cformat("\nAt error exit:\n"))
            printsummary(qh, ferr(qh))
            if u32(qh, QH_PRINTstatistics):
                collectstatistics(qh)
                allstatistics(qh)
                printstatistics(qh, ferr(qh), cstr("at error exit"))
                mem_statistics(qh, ferr(qh))
        if u32(qh, QH_PRINTprecision):
            printstats(qh, ferr(qh), Int(i32(qh, QH_qhstat + QHSTAT_precision)), out_at[Int32](0))
    if not exitcode:
        exitcode = qh_ERRother
    elif exitcode == qh_ERRprec and not u32(qh, QH_PREmerge):
        printhelp_degenerate(qh, ferr(qh))
    elif exitcode == qh_ERRqhull:
        printhelp_internal(qh, ferr(qh))
    elif exitcode == qh_ERRsingular:
        printhelp_singular(qh, ferr(qh))
    elif exitcode == qh_ERRdebug:
        fprintf(qh, 8016, cptr(ferr(qh)), cformat("qhull exit due to qh_ERRdebug\n"))
    elif exitcode == qh_ERRtopology or exitcode == qh_ERRwide or exitcode == qh_ERRprec:
        if u32(qh, QH_NOpremerge) and not u32(qh, QH_MERGING):
            printhelp_degenerate(qh, ferr(qh))
        elif exitcode == qh_ERRtopology:
            printhelp_topology(qh, ferr(qh))
        elif exitcode == qh_ERRwide:
            printhelp_wide(qh, ferr(qh))
    elif exitcode > 255:
        fprintf(qh, 6426, cptr(ferr(qh)), cformat("qhull internal error (qh_errexit): exit code %d is greater than 255.  Invalid argument for exit().  Replaced with 255\n"), Int32(exitcode))
        exitcode = 255
    if u32(qh, QH_NOerrexit):
        fprintf(qh, 6187, cptr(ferr(qh)), cformat("qhull internal error (qh_errexit): either error while reporting error QH%d, or qh.NOerrexit not cleared after setjmp(). Exit program with error status %d\n"), Int32(i32(qh, QH_last_errcode)), Int32(exitcode))
        qh_exit(exitcode)
    set_u32(qh, QH_ERREXITcalled, 0)
    set_u32(qh, QH_NOerrexit, 1)
    set_u32(qh, QH_ALLOWrestart, 0)
    raise QhullFailure(exitcode, False, errexit_buffer(qh))


def errprint(qh: UInt64, string: UInt64, atfacet_in: UInt64, otherfacet_in: UInt64, atridge: UInt64,
             atvertex: UInt64) raises QhullFailure:
    """qh_errprint: prints the given facets, ridge and vertex to qh.ferr."""
    var atfacet = atfacet_in
    var otherfacet = otherfacet_in
    if atvertex:
        fprintf(qh, 8138, cptr(ferr(qh)), cformat("%s VERTEX:\n"), cptr(string))
        printvertex(qh, ferr(qh), atvertex)
    if atridge:
        fprintf(qh, 8137, cptr(ferr(qh)), cformat("%s RIDGE:\n"), cptr(string))
        printridge(qh, ferr(qh), atridge)
        var top = ptr(atridge, RIDGE_top)
        var bottom = ptr(atridge, RIDGE_bottom)
        if not atfacet:
            atfacet = top
        if not otherfacet:
            otherfacet = bottom if top == atfacet else top  # otherfacet_
        if top and top != atfacet and top != otherfacet:
            printfacet(qh, ferr(qh), top)
        if bottom and bottom != atfacet and bottom != otherfacet:
            printfacet(qh, ferr(qh), bottom)
    if atfacet:
        fprintf(qh, 8135, cptr(ferr(qh)), cformat("%s FACET:\n"), cptr(string))
        printfacet(qh, ferr(qh), atfacet)
    if otherfacet:
        fprintf(qh, 8136, cptr(ferr(qh)), cformat("%s OTHER FACET:\n"), cptr(string))
        printfacet(qh, ferr(qh), otherfacet)
    if (ptr(qh, QH_fout) and u32(qh, QH_FORCEoutput) and atfacet and not u32(qh, QH_QHULLfinished)
            and not i32(qh, QH_IStracing)):
        fprintf(qh, 8139, cptr(ferr(qh)), cformat("ERRONEOUS and NEIGHBORING FACETS to output\n"))
        for i in range(Int(qh_PRINTEND)):
            printneighborhood(qh, ptr(qh, QH_fout), i32(qh, QH_PRINTout + i * 4),
                                                            atfacet, otherfacet, UInt32(0))


def printfacetlist(qh: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32) raises QhullFailure:
    """qh_printfacetlist: all fields of a facet list and/or a set of facets, to qh.ferr."""
    if facetlist:
        _ = checklists(qh, facetlist)
    fprintf(qh, 9424, cptr(ferr(qh)), cformat("printfacetlist: vertices\n"))
    printbegin(qh, ferr(qh), qh_PRINTfacets, facetlist, facets, printall)
    if facetlist:
        fprintf(qh, 9413, cptr(ferr(qh)), cformat("printfacetlist: facetlist\n"))
        var facet = facetlist
        while facet and ptr(facet, FACET_next):  # FORALLfacet_
            printafacet(qh, ferr(qh), qh_PRINTfacets, facet, printall)
            facet = ptr(facet, FACET_next)
    if facets:
        fprintf(qh, 9414, cptr(ferr(qh)), cformat("printfacetlist: %d facets\n"), Int32(set_size(qh, facets)))
        var facetp = facets + UInt64(SET_e)  # FOREACHfacet_
        var facet = ptr(facetp, 0)
        while facet:
            printafacet(qh, ferr(qh), qh_PRINTfacets, facet, printall)
            facetp += 8
            facet = ptr(facetp, 0)
    fprintf(qh, 9412, cptr(ferr(qh)), cformat("printfacetlist: end\n"))
    printend(qh, ferr(qh), qh_PRINTfacets, facetlist, facets, printall)


def printhelp_degenerate(qh: UInt64, fp: UInt64) raises QhullFailure:
    """qh_printhelp_degenerate: help for a precision error (qh_ERRprec)."""
    if u32(qh, QH_MERGEexact) or u32(qh, QH_PREmerge) or f64(qh, QH_JOGGLEmax) < REALmax / 2:
        fprintf(qh, 9368, cptr(fp), cformat("\nA Qhull error has occurred.  Qhull should have corrected the above\nprecision error.  Please send the input and all of the output to\nqhull_bug@qhull.org\n"))
    else:
        comptime if not qh_QUICKhelp:
            fprintf(qh, 9369, cptr(fp), cformat("\nPrecision problems were detected during construction of the convex hull.\nThis occurs because convex hull algorithms assume that calculations are\nexact, but floating-point arithmetic has roundoff errors.\n\nTo correct for precision problems, do not use 'Q0'.  By default, Qhull\nselects 'C-0' or 'Qx' and merges non-convex facets.  With option 'QJ',\nQhull joggles the input to prevent precision problems.  See \"Imprecision\nin Qhull\" (qh-impre.htm).\n\nIf you use 'Q0', the output may include\ncoplanar ridges, concave ridges, and flipped facets.  In 4-d and higher,\nQhull may produce a ridge with four neighbors or two facets with the same \nvertices.  Qhull reports these events when they occur.  It stops when a\nconcave ridge, flipped facet, or duplicate facet occurs.\n"))
            if u32(qh, QH_DELAUNAY) and not u32(qh, QH_SCALElast) and f64(qh, QH_MAXabs_coord) > 1e4:
                fprintf(qh, 9371, cptr(fp), cformat("\nWhen computing the Delaunay triangulation of coordinates > 1.0,\n  - use 'Qbb' to scale the last coordinate to [0,m] (max previous coordinate)\n"))
            if u32(qh, QH_DELAUNAY) and not u32(qh, QH_ATinfinity):
                fprintf(qh, 9372, cptr(fp), cformat("When computing the Delaunay triangulation:\n  - use 'Qz' to add a point at-infinity.  This reduces precision problems.\n"))
            fprintf(qh, 9373, cptr(fp), cformat("\nIf you need triangular output:\n  - use option 'Qt' to triangulate the output\n  - use option 'QJ' to joggle the input points and remove precision errors\n  - use option 'Ft'.  It triangulates non-simplicial facets with added points.\n\nIf you must use 'Q0',\ntry one or more of the following options.  They can not guarantee an output.\n  - use 'QbB' to scale the input to a cube.\n  - use 'Po' to produce output and prevent partitioning for flipped facets\n  - use 'V0' to set min. distance to visible facet as 0 instead of roundoff\n  - use 'En' to specify a maximum roundoff error less than %2.2g.\n  - options 'Qf', 'Qbb', and 'QR0' may also help\n"), Float64(f64(qh, QH_DISTround)))
            fprintf(qh, 9374, cptr(fp), cformat("\nTo guarantee simplicial output:\n  - use option 'Qt' to triangulate the output\n  - use option 'QJ' to joggle the input points and remove precision errors\n  - use option 'Ft' to triangulate the output by adding points\n  - use exact arithmetic (see \"Imprecision in Qhull\", qh-impre.htm)\n"))


def printhelp_internal(qh: UInt64, fp: UInt64) raises QhullFailure:
    """qh_printhelp_internal: help for a qhull internal error (qh_ERRqhull)."""
    comptime if not qh_QUICKhelp:
        fprintf(qh, 9426, cptr(fp), cformat("\nA Qhull internal error has occurred.  Please send the input and output to\nqhull_bug@qhull.org. If you can duplicate the error with logging ('T4z'), please\ninclude the log file.\n"))


def printhelp_narrowhull(qh: UInt64, fp: UInt64, minangle: Float64) raises QhullFailure:
    fprintf(qh, 7089, cptr(fp), cformat("qhull precision warning: The initial hull is narrow.  Is the input lower\ndimensional (e.g., a square in 3-d instead of a cube)?  Cosine of the minimum\nangle is %.16f.  If so, Qhull may produce a wide facet.\nOptions 'Qs' (search all points), 'Qbb' (scale last coordinate), or\n'QbB' (scale to unit box) may remove this warning.\nSee 'Limitations' in qh-impre.htm.  Use 'Pp' to skip this warning.\n"), Float64(-minangle))


def printhelp_singular(qh: UInt64, fp: UInt64) raises QhullFailure:
    """qh_printhelp_singular: help for singular input (qh_ERRsingular)."""
    var hull_dim = i32(qh, QH_hull_dim)
    fprintf(qh, 9376, cptr(fp), cformat("\nThe input to qhull appears to be less than %d dimensional, or a\ncomputation has overflowed.\n\nQhull could not construct a clearly convex simplex from points:\n"), Int32(hull_dim))
    printvertexlist(qh, fp, cstr(""), ptr(qh, QH_facet_list), UInt64(0), qh_ALL)
    comptime if not qh_QUICKhelp:
        fprintf(qh, 9377, cptr(fp), cformat("\nThe center point is coplanar with a facet, or a vertex is coplanar\nwith a neighboring facet.  The maximum round off error for\ncomputing distances is %2.2g.  The center point, facets and distances\nto the center point are as follows:\n\n"), Float64(f64(qh, QH_DISTround)))
    printpointid(qh, fp, cstr("center point"), i32(qh, QH_hull_dim),
                                               ptr(qh, QH_interior_point), qh_IDunknown)
    fprintf(qh, 9378, cptr(fp), cformat("\n"))
    var facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):  # FORALLfacets
        fprintf(qh, 9379, cptr(fp), cformat("facet"))
        var vertices = ptr(facet, FACET_vertices)
        if vertices:  # FOREACHvertex_
            var vertexp = vertices + UInt64(SET_e)
            var vertex = ptr(vertexp, 0)
            while vertex:
                var id = point_id(qh, ptr(vertex, VERTEX_point))
                fprintf(qh, 9380, cptr(fp), cformat(" p%d"), Int32(id))
                vertexp += 8
                vertex = ptr(vertexp, 0)
        zinc_(qh, Zdistio)
        var dist: Float64
        dist = distplane_value(qh, ptr(qh, QH_interior_point), facet)
        fprintf(qh, 9381, cptr(fp), cformat(" distance= %4.2g\n"), Float64(dist))
        facet = ptr(facet, FACET_next)
    comptime if not qh_QUICKhelp:
        if u32(qh, QH_HALFspace):
            fprintf(qh, 9382, cptr(fp), cformat("\nThese points are the dual of the given halfspaces.  They indicate that\nthe intersection is degenerate.\n"))
        fprintf(qh, 9383, cptr(fp), cformat("\nThese points either have a maximum or minimum x-coordinate, or\nthey maximize the determinant for k coordinates.  Trial points\nare first selected from points that maximize a coordinate.\n"))
        if i32(qh, QH_hull_dim) >= qh_INITIALmax:
            fprintf(qh, 9384, cptr(fp), cformat("\nBecause of the high dimension, the min x-coordinate and max-coordinate\npoints are used if the determinant is non-zero.  Option 'Qs' will\ndo a better, though much slower, job.  Instead of 'Qs', you can change\nthe points by randomly rotating the input with 'QR0'.\n"))
    fprintf(qh, 9385, cptr(fp), cformat("\nThe min and max coordinates for each dimension are:\n"))
    for k in range(Int(i32(qh, QH_hull_dim))):
        var minimum = REALmax
        var maximum = -REALmax
        var coord = ptr(qh, QH_first_point) + UInt64(k * 8)
        var i = i32(qh, QH_num_points)
        while i:
            i -= 1
            var c = f64(coord, 0)
            if maximum < c:  # maximize_
                maximum = c
            if minimum > c:  # minimize_
                minimum = c
            coord += UInt64(Int(i32(qh, QH_hull_dim)) * 8)
        fprintf(qh, 9386, cptr(fp), cformat("  %d:  %8.4g  %8.4g  difference= %4.4g\n"), Int32(k), Float64(minimum), Float64(maximum), Float64(maximum - minimum))
    comptime if not qh_QUICKhelp:
        fprintf(qh, 9387, cptr(fp), cformat("\nIf the input should be full dimensional, you have several options that\nmay determine an initial simplex:\n  - use 'QJ'  to joggle the input and make it full dimensional\n  - use 'QbB' to scale the points to the unit cube\n  - use 'QR0' to randomly rotate the input for different maximum points\n  - use 'Qs'  to search all points for the initial simplex\n  - use 'En'  to specify a maximum roundoff error less than %2.2g.\n  - trace execution with 'T3' to see the determinant for each point.\n"), Float64(f64(qh, QH_DISTround)))
        fprintf(qh, 9389, cptr(fp), cformat("\nIf the input is lower dimensional:\n  - use 'QJ' to joggle the input and make it full dimensional\n  - use 'Qbk:0Bk:0' to delete coordinate k from the input.  You should\n    pick the coordinate with the least range.  The hull will have the\n    correct topology.\n  - determine the flat containing the points, rotate the points\n    into a coordinate plane, and delete the other coordinates.\n  - add one or more points to make the input full dimensional.\n"))


def printhelp_topology(qh: UInt64, fp: UInt64) raises QhullFailure:
    """qh_printhelp_topology: help for a topology error (qh_ERRtopology)."""
    comptime if not qh_QUICKhelp:
        fprintf(qh, 9427, cptr(fp), cformat("\nA Qhull topology error has occurred.  Qhull did not recover from facet merges and vertex merges.\nThis usually occurs when the input is nearly degenerate and substantial merging has occurred.\nSee http://www.qhull.org/html/qh-impre.htm#limit\n"))


def printhelp_wide(qh: UInt64, fp: UInt64) raises QhullFailure:
    comptime if not qh_QUICKhelp:
        fprintf(qh, 9428, cptr(fp), cformat("\nA wide merge error has occurred.  Qhull has produced a wide facet due to facet merges and vertex merges.\nThis usually occurs when the input is nearly degenerate and substantial merging has occurred.\nSee http://www.qhull.org/html/qh-impre.htm#limit\n"))

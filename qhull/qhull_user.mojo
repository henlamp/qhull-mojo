# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull invocation and error handling (user_r.c).

Native errors unwind to the invocation boundary; external C callers retain
their own jump buffer.
"""
from cstdio import cformat, stderr_file, VERSION
from qhull_errors import QhullFailure, NATIVE_CLEANUP_BOUNDARY
from build_mode import CALLBACKS
from std.ffi import external_call
from qhull_layout import *
from qhull_libqhull import printsummary, qhull
from qhull_geom import distplane_value, ferr, point_id
from qhull_geom2 import sethalfspace_all
from qhull_global import init_B, initflags, initqhull_start, option
from qhull_mem import mem_check, mem_init, mem_statistics
from qhull_set import set_size
from qhull_stat import allstatistics, collectstatistics, printstatistics, printstats, zval_, zinc_
from qhull_poly2 import check_output, check_points, checklists
from qhull_io import (
    prepare_output, printafacet, printbegin, printend, printfacet, printneighborhood, printpointid, printridge,
    printvertex, printvertexlist, produce_output, setfeasible,
)
from refs import Ref, Set
from structs import Facet, JumpBuffer, QhT, Ridge, Vertex
from qhull import cstr, errexit, fprintf, qh_exit, qh_free

comptime qh_ALL = True
comptime new_qhull_continue: Int32 = -1


@inline(.always)
def addr(qh: UInt64, offset: Int) -> Int64:
    return Int64(qh + UInt64(offset))


def user_memsizes(qh: Ref[QhT]):
    """qh_user_memsizes: no user-defined memory sizes."""
    pass


def new_qhull(qh: Ref[QhT], dim: Int32, numpoints: Int32, points: Ref[Float64], ismalloc: Bool,
              command: Ref[UInt8], outfile: Ref[NoneType], errfile: Ref[NoneType]) -> Int32:
    try:
        var begin = new_qhull_begin(qh, dim, numpoints, points, command, outfile, errfile)
        if begin != new_qhull_continue:
            return begin
        comptime if CALLBACKS:
            var code = external_call["qhm_compat_run", Int32](qh, dim, numpoints, points, ismalloc, command, outfile)
            return new_qhull_end(qh, code)
        else:
            new_qhull_run(qh, dim, numpoints, points, UInt32(ismalloc), command, outfile)
            return new_qhull_end(qh, 0)
    except failure:
        return new_qhull_end(qh, failure.code)


def new_qhull_begin(qh: Ref[QhT], dim: Int32, numpoints: Int32, points: Ref[Float64], qhull_cmd: Ref[UInt8], outfile: Ref[NoneType],
                    errfile_in: Ref[NoneType]) raises QhullFailure -> Int32:
    """Initialize the invocation and return a status or the continue marker."""
    var errfile = errfile_in
    if not errfile:
        errfile = stderr_file()
    if not qh[].qhmem.ferr:
        mem_init(qh, errfile)
    else:
        mem_check(qh)
    if (external_call["strncmp", Int32](qhull_cmd, cstr("qhull "), UInt64(6))
            and external_call["strcmp", Int32](qhull_cmd, cstr("qhull")) != 0):
        fprintf(qh, 6186, errfile.address, cformat("qhull error (qh_new_qhull): start qhull_cmd argument with \"qhull \" or set to \"qhull\"\n"))
        return qh_ERRinput
    initqhull_start(qh, None, outfile, errfile)
    if numpoints == 0 and not points:
        if qh[].IStracing >= 1:
            fprintf(qh, 1047, ferr(qh).address, cformat("qh_new_qhull: initialize Qhull\n"))
        return 0
    if qh[].IStracing >= 1:
        fprintf(qh, 1044, ferr(qh).address, cformat("qh_new_qhull: build new Qhull for %d %d-d points with %s\n"), Int32(numpoints), Int32(dim), qhull_cmd.address)
    return new_qhull_continue


def new_qhull_run(qh: Ref[QhT], dim: Int32, numpoints: Int32, points: Ref[Float64], ismalloc: UInt32, qhull_cmd: Ref[UInt8],
                  outfile: Ref[NoneType]) raises QhullFailure:
    """Construct and prepare the requested hull."""
    qh[].NOerrexit = False
    initflags(qh, qhull_cmd)
    if qh[].DELAUNAY:
        qh[].PROJECTdelaunay = True
    var hulldim: Int32
    var new_points: Ref[Float64]
    var new_ismalloc: UInt32
    if qh[].HALFspace:
        hulldim = dim - 1
        setfeasible(qh, hulldim)
        new_points = sethalfspace_all(qh, dim, numpoints, points, qh[].feasible_point)
        new_ismalloc = 1
        if ismalloc:
            qh_free(points)
    else:
        hulldim = dim
        new_points = points
        new_ismalloc = ismalloc
    init_B(qh, new_points, numpoints, hulldim, new_ismalloc != 0)
    qhull(qh)
    check_output(qh)
    if outfile:
        produce_output(qh)
    else:
        prepare_output(qh)
    if (qh[].VERIFYoutput and not qh[].FORCEoutput and not qh[].STOPadd
            and not qh[].STOPcone and not qh[].STOPpoint):
        check_points(qh)


def new_qhull_end(qh: Ref[QhT], exitcode: Int32) -> Int32:
    """Restore the error-boundary state and return the status."""
    qh[].NOerrexit = True
    return exitcode


def errexit_buffer(qh: Ref[QhT]) -> Ref[JumpBuffer]:
    """Address of the caller's C error boundary."""
    return Ref(to=qh[].errexit)


def errexit_impl(qh: Ref[QhT], exitcode_in: Int32, facet: Ref[Facet], ridge: Ref[Ridge]) raises QhullFailure:
    """Report the error and raise the native failure or exit the program."""
    if qh[].NOerrexit == NATIVE_CLEANUP_BOUNDARY:
        # Do not traverse partially released geometry to print diagnostics.
        raise QhullFailure(exitcode_in if exitcode_in else qh_ERRother, False, errexit_buffer(qh))
    var exitcode = exitcode_in
    qh[].tracefacet = None
    qh[].traceridge = None
    qh[].tracevertex = None
    if qh[].ERREXITcalled:
        fprintf(qh, 8126, ferr(qh).address, cformat("\nqhull error while handling previous error in qh_errexit.  Exit program\n"))
        qh_exit(qh_ERRother)
    qh[].ERREXITcalled = True
    if not qh[].QHULLfinished:
        var clock = UInt64(external_call["clock", Int64]())
        qh[].hulltime = clock - qh[].hulltime
    errprint(qh, cstr("ERRONEOUS"), facet, None, ridge, None)
    option(qh, "_maxoutside", r=qh[].MAXoutside)
    fprintf(qh, 8127, ferr(qh).address, cformat("\nWhile executing: %s | %s\n"), Ref(to=qh[].rbox_command[0]).address, Ref(to=qh[].qhull_command[0]).address)
    fprintf(qh, 8128, ferr(qh).address, cformat("Options selected for Qhull %s:\n%s\n"), cformat(VERSION), Ref(to=qh[].qhull_options[0]).address)
    if qh[].furthest_id >= 0:
        fprintf(qh, 8129, ferr(qh).address, cformat("Last point added to hull was p%d."), Int32(qh[].furthest_id))
        if zval_(qh, Ztotmerge):
            fprintf(qh, 8130, ferr(qh).address, cformat("  Last merge was #%d."), Int32(zval_(qh, Ztotmerge)))
        if qh[].QHULLfinished:
            fprintf(qh, 8131, ferr(qh).address, cformat("\nQhull has finished constructing the hull."))
        elif qh[].POSTmerging:
            fprintf(qh, 8132, ferr(qh).address, cformat("\nQhull has started post-merging."))
        fprintf(qh, 8133, ferr(qh).address, cformat("\n"))
    if qh[].FORCEoutput and (qh[].QHULLfinished or (not facet and not ridge)):
        produce_output(qh)
    elif exitcode != qh_ERRinput:
        if exitcode != qh_ERRsingular and zval_(qh, Zsetplane) > qh[].hull_dim + 1:
            fprintf(qh, 8134, ferr(qh).address, cformat("\nAt error exit:\n"))
            printsummary(qh, ferr(qh))
            if qh[].PRINTstatistics:
                collectstatistics(qh)
                allstatistics(qh)
                printstatistics(qh, ferr(qh), cstr("at error exit"))
                mem_statistics(qh, ferr(qh))
        if qh[].PRINTprecision:
            printstats(qh, ferr(qh), Int(qh[].qhstat.precision), None)
    if not exitcode:
        exitcode = qh_ERRother
    elif exitcode == qh_ERRprec and not qh[].PREmerge:
        printhelp_degenerate(qh, ferr(qh))
    elif exitcode == qh_ERRqhull:
        printhelp_internal(qh, ferr(qh))
    elif exitcode == qh_ERRsingular:
        printhelp_singular(qh, ferr(qh))
    elif exitcode == qh_ERRdebug:
        fprintf(qh, 8016, ferr(qh).address, cformat("qhull exit due to qh_ERRdebug\n"))
    elif exitcode == qh_ERRtopology or exitcode == qh_ERRwide or exitcode == qh_ERRprec:
        if qh[].NOpremerge and not qh[].MERGING:
            printhelp_degenerate(qh, ferr(qh))
        elif exitcode == qh_ERRtopology:
            printhelp_topology(qh, ferr(qh))
        elif exitcode == qh_ERRwide:
            printhelp_wide(qh, ferr(qh))
    elif exitcode > 255:
        fprintf(qh, 6426, ferr(qh).address, cformat("qhull internal error (qh_errexit): exit code %d is greater than 255.  Invalid argument for exit().  Replaced with 255\n"), Int32(exitcode))
        exitcode = 255
    if qh[].NOerrexit:
        fprintf(qh, 6187, ferr(qh).address, cformat("qhull internal error (qh_errexit): either error while reporting error QH%d, or qh.NOerrexit not cleared after setjmp(). Exit program with error status %d\n"), Int32(qh[].last_errcode), Int32(exitcode))
        qh_exit(exitcode)
    qh[].ERREXITcalled = False
    qh[].NOerrexit = True
    qh[].ALLOWrestart = False
    raise QhullFailure(exitcode, False, errexit_buffer(qh))


def errprint(qh: Ref[QhT], string: Ref[UInt8], atfacet_in: Ref[Facet], otherfacet_in: Ref[Facet], atridge: Ref[Ridge],
             atvertex: Ref[Vertex]) raises QhullFailure:
    """qh_errprint: prints the given facets, ridge and vertex to qh.ferr."""
    var atfacet = atfacet_in
    var otherfacet = otherfacet_in
    if atvertex:
        fprintf(qh, 8138, ferr(qh).address, cformat("%s VERTEX:\n"), string.address)
        printvertex(qh, ferr(qh), atvertex)
    if atridge:
        fprintf(qh, 8137, ferr(qh).address, cformat("%s RIDGE:\n"), string.address)
        printridge(qh, ferr(qh), atridge)
        var top = atridge[].top
        var bottom = atridge[].bottom
        if not atfacet:
            atfacet = top
        if not otherfacet:
            otherfacet = bottom if top == atfacet else top  # otherfacet_
        if top and top != atfacet and top != otherfacet:
            printfacet(qh, ferr(qh), top)
        if bottom and bottom != atfacet and bottom != otherfacet:
            printfacet(qh, ferr(qh), bottom)
    if atfacet:
        fprintf(qh, 8135, ferr(qh).address, cformat("%s FACET:\n"), string.address)
        printfacet(qh, ferr(qh), atfacet)
    if otherfacet:
        fprintf(qh, 8136, ferr(qh).address, cformat("%s OTHER FACET:\n"), string.address)
        printfacet(qh, ferr(qh), otherfacet)
    if (qh[].fout and qh[].FORCEoutput and atfacet and not qh[].QHULLfinished
            and not qh[].IStracing):
        fprintf(qh, 8139, ferr(qh).address, cformat("ERRONEOUS and NEIGHBORING FACETS to output\n"))
        for i in range(Int(qh_PRINTEND)):
            printneighborhood(qh, qh[].fout, qh[].PRINTout[i],
                                                            atfacet, otherfacet, False)


def printfacetlist(qh: Ref[QhT], facetlist: Ref[Facet], facets: Set[Facet], printall: Bool) raises QhullFailure:
    """qh_printfacetlist: all fields of a facet list and/or a set of facets, to qh.ferr."""
    if facetlist:
        _ = checklists(qh, facetlist)
    fprintf(qh, 9424, ferr(qh).address, cformat("printfacetlist: vertices\n"))
    printbegin(qh, ferr(qh), qh_PRINTfacets, facetlist, facets, printall)
    if facetlist:
        fprintf(qh, 9413, ferr(qh).address, cformat("printfacetlist: facetlist\n"))
        var facet = facetlist
        while facet and facet[].next:  # FORALLfacet_
            printafacet(qh, ferr(qh), qh_PRINTfacets, facet, printall)
            facet = facet[].next
    if facets:
        fprintf(qh, 9414, ferr(qh).address, cformat("printfacetlist: %d facets\n"), Int32(set_size(qh, facets)))
        for facet in facets:
            printafacet(qh, ferr(qh), qh_PRINTfacets, facet, printall)
    fprintf(qh, 9412, ferr(qh).address, cformat("printfacetlist: end\n"))
    printend(qh, ferr(qh), qh_PRINTfacets, facetlist, facets, printall)


def printhelp_degenerate(qh: Ref[QhT], fp: Ref[NoneType]) raises QhullFailure:
    """qh_printhelp_degenerate: help for a precision error (qh_ERRprec)."""
    if qh[].MERGEexact or qh[].PREmerge or qh[].JOGGLEmax < REALmax / 2:
        fprintf(qh, 9368, fp.address, cformat("\nA Qhull error has occurred.  Qhull should have corrected the above\nprecision error.  Please send the input and all of the output to\nqhull_bug@qhull.org\n"))
    else:
        comptime if not qh_QUICKhelp:
            fprintf(qh, 9369, fp.address, cformat("\nPrecision problems were detected during construction of the convex hull.\nThis occurs because convex hull algorithms assume that calculations are\nexact, but floating-point arithmetic has roundoff errors.\n\nTo correct for precision problems, do not use 'Q0'.  By default, Qhull\nselects 'C-0' or 'Qx' and merges non-convex facets.  With option 'QJ',\nQhull joggles the input to prevent precision problems.  See \"Imprecision\nin Qhull\" (qh-impre.htm).\n\nIf you use 'Q0', the output may include\ncoplanar ridges, concave ridges, and flipped facets.  In 4-d and higher,\nQhull may produce a ridge with four neighbors or two facets with the same \nvertices.  Qhull reports these events when they occur.  It stops when a\nconcave ridge, flipped facet, or duplicate facet occurs.\n"))
            if qh[].DELAUNAY and not qh[].SCALElast and qh[].MAXabs_coord > 1e4:
                fprintf(qh, 9371, fp.address, cformat("\nWhen computing the Delaunay triangulation of coordinates > 1.0,\n  - use 'Qbb' to scale the last coordinate to [0,m] (max previous coordinate)\n"))
            if qh[].DELAUNAY and not qh[].ATinfinity:
                fprintf(qh, 9372, fp.address, cformat("When computing the Delaunay triangulation:\n  - use 'Qz' to add a point at-infinity.  This reduces precision problems.\n"))
            fprintf(qh, 9373, fp.address, cformat("\nIf you need triangular output:\n  - use option 'Qt' to triangulate the output\n  - use option 'QJ' to joggle the input points and remove precision errors\n  - use option 'Ft'.  It triangulates non-simplicial facets with added points.\n\nIf you must use 'Q0',\ntry one or more of the following options.  They can not guarantee an output.\n  - use 'QbB' to scale the input to a cube.\n  - use 'Po' to produce output and prevent partitioning for flipped facets\n  - use 'V0' to set min. distance to visible facet as 0 instead of roundoff\n  - use 'En' to specify a maximum roundoff error less than %2.2g.\n  - options 'Qf', 'Qbb', and 'QR0' may also help\n"), Float64(qh[].DISTround))
            fprintf(qh, 9374, fp.address, cformat("\nTo guarantee simplicial output:\n  - use option 'Qt' to triangulate the output\n  - use option 'QJ' to joggle the input points and remove precision errors\n  - use option 'Ft' to triangulate the output by adding points\n  - use exact arithmetic (see \"Imprecision in Qhull\", qh-impre.htm)\n"))


def printhelp_internal(qh: Ref[QhT], fp: Ref[NoneType]) raises QhullFailure:
    """qh_printhelp_internal: help for a qhull internal error (qh_ERRqhull)."""
    comptime if not qh_QUICKhelp:
        fprintf(qh, 9426, fp.address, cformat("\nA Qhull internal error has occurred.  Please send the input and output to\nqhull_bug@qhull.org. If you can duplicate the error with logging ('T4z'), please\ninclude the log file.\n"))


def printhelp_narrowhull(qh: Ref[QhT], fp: Ref[NoneType], minangle: Float64) raises QhullFailure:
    fprintf(qh, 7089, fp.address, cformat("qhull precision warning: The initial hull is narrow.  Is the input lower\ndimensional (e.g., a square in 3-d instead of a cube)?  Cosine of the minimum\nangle is %.16f.  If so, Qhull may produce a wide facet.\nOptions 'Qs' (search all points), 'Qbb' (scale last coordinate), or\n'QbB' (scale to unit box) may remove this warning.\nSee 'Limitations' in qh-impre.htm.  Use 'Pp' to skip this warning.\n"), Float64(-minangle))


def printhelp_singular(qh: Ref[QhT], fp: Ref[NoneType]) raises QhullFailure:
    """qh_printhelp_singular: help for singular input (qh_ERRsingular)."""
    var hull_dim = qh[].hull_dim
    fprintf(qh, 9376, fp.address, cformat("\nThe input to qhull appears to be less than %d dimensional, or a\ncomputation has overflowed.\n\nQhull could not construct a clearly convex simplex from points:\n"), Int32(hull_dim))
    printvertexlist(qh, fp, cstr(""), qh[].facet_list, None, qh_ALL)
    comptime if not qh_QUICKhelp:
        fprintf(qh, 9377, fp.address, cformat("\nThe center point is coplanar with a facet, or a vertex is coplanar\nwith a neighboring facet.  The maximum round off error for\ncomputing distances is %2.2g.  The center point, facets and distances\nto the center point are as follows:\n\n"), Float64(qh[].DISTround))
    printpointid(qh, fp, cstr("center point"), qh[].hull_dim,
                                               qh[].interior_point, qh_IDunknown)
    fprintf(qh, 9378, fp.address, cformat("\n"))
    var facet = qh[].facet_list
    while facet and facet[].next:  # FORALLfacets
        fprintf(qh, 9379, fp.address, cformat("facet"))
        for vertex in facet[].vertices:
            fprintf(qh, 9380, fp.address, cformat(" p%d"), Int32(point_id(qh, vertex[].point)))
        zinc_(qh, Zdistio)
        var dist: Float64
        dist = distplane_value(qh, qh[].interior_point, facet)
        fprintf(qh, 9381, fp.address, cformat(" distance= %4.2g\n"), Float64(dist))
        facet = facet[].next
    comptime if not qh_QUICKhelp:
        if qh[].HALFspace:
            fprintf(qh, 9382, fp.address, cformat("\nThese points are the dual of the given halfspaces.  They indicate that\nthe intersection is degenerate.\n"))
        fprintf(qh, 9383, fp.address, cformat("\nThese points either have a maximum or minimum x-coordinate, or\nthey maximize the determinant for k coordinates.  Trial points\nare first selected from points that maximize a coordinate.\n"))
        if qh[].hull_dim >= qh_INITIALmax:
            fprintf(qh, 9384, fp.address, cformat("\nBecause of the high dimension, the min x-coordinate and max-coordinate\npoints are used if the determinant is non-zero.  Option 'Qs' will\ndo a better, though much slower, job.  Instead of 'Qs', you can change\nthe points by randomly rotating the input with 'QR0'.\n"))
    fprintf(qh, 9385, fp.address, cformat("\nThe min and max coordinates for each dimension are:\n"))
    for k in range(Int(qh[].hull_dim)):
        var minimum = REALmax
        var maximum = -REALmax
        var coord = qh[].first_point + k
        var i = qh[].num_points
        while i:
            i -= 1
            var c = coord[]
            if maximum < c:  # maximize_
                maximum = c
            if minimum > c:  # minimize_
                minimum = c
            coord += Int(qh[].hull_dim)
        fprintf(qh, 9386, fp.address, cformat("  %d:  %8.4g  %8.4g  difference= %4.4g\n"), Int32(k), Float64(minimum), Float64(maximum), Float64(maximum - minimum))
    comptime if not qh_QUICKhelp:
        fprintf(qh, 9387, fp.address, cformat("\nIf the input should be full dimensional, you have several options that\nmay determine an initial simplex:\n  - use 'QJ'  to joggle the input and make it full dimensional\n  - use 'QbB' to scale the points to the unit cube\n  - use 'QR0' to randomly rotate the input for different maximum points\n  - use 'Qs'  to search all points for the initial simplex\n  - use 'En'  to specify a maximum roundoff error less than %2.2g.\n  - trace execution with 'T3' to see the determinant for each point.\n"), Float64(qh[].DISTround))
        fprintf(qh, 9389, fp.address, cformat("\nIf the input is lower dimensional:\n  - use 'QJ' to joggle the input and make it full dimensional\n  - use 'Qbk:0Bk:0' to delete coordinate k from the input.  You should\n    pick the coordinate with the least range.  The hull will have the\n    correct topology.\n  - determine the flat containing the points, rotate the points\n    into a coordinate plane, and delete the other coordinates.\n  - add one or more points to make the input full dimensional.\n"))


def printhelp_topology(qh: Ref[QhT], fp: Ref[NoneType]) raises QhullFailure:
    """qh_printhelp_topology: help for a topology error (qh_ERRtopology)."""
    comptime if not qh_QUICKhelp:
        fprintf(qh, 9427, fp.address, cformat("\nA Qhull topology error has occurred.  Qhull did not recover from facet merges and vertex merges.\nThis usually occurs when the input is nearly degenerate and substantial merging has occurred.\nSee http://www.qhull.org/html/qh-impre.htm#limit\n"))


def printhelp_wide(qh: Ref[QhT], fp: Ref[NoneType]) raises QhullFailure:
    comptime if not qh_QUICKhelp:
        fprintf(qh, 9428, fp.address, cformat("\nA wide merge error has occurred.  Qhull has produced a wide facet due to facet merges and vertex merges.\nThis usually occurs when the input is nearly degenerate and substantial merging has occurred.\nSee http://www.qhull.org/html/qh-impre.htm#limit\n"))

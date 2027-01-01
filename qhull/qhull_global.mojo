# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Option parsing and qhT initialization and cleanup (global_r.c).

Local buffers cross call boundaries using typed pointers, not integer addresses.
"""
from cstdio import cformat, stderr_file, stdin_file, VERSION2
from qhull_errors import QhullFailure, NATIVE_CLEANUP_BOUNDARY
from std.collections import Array
from std.ffi import external_call
from qhull import cstr, errexit, fprintf, fprintf_stderr, qh_exit, qh_free
from qhull_layout import *
from qhull_geom import fabs_, ferr, fmax_, qh_IDnone
from qhull_geom2 import REALmin, gram_schmidt, projectinput, rotateinput, scaleinput
from qhull_mem import mem_alloc, mem_free, mem_init, mem_initbuffers, mem_setup, mem_size
from qhull_poly import UINT_MAX, delfacet, delridge, delvertex, tracing
from qhull_random import RANDOM_MAX, argv_to_command, rand, randommatrix, srand, strlen, strtod, strtol
from qhull_set import (
    SETT_SIZE, larger_quick, set_free, set_freelong, set_new, set_size, set_tempfree_all, set_truncate,
)
from qhull_stat import INT_MIN, initstatistics
from qhull_user import user_memsizes
from qhull_io import copyfilename, skipfilename
from refs import CBool, Ref, Set
from structs import Facet, Merge, QhT, Ridge, Vertex

# user_r.h / libqhull_r.h constants
comptime FILENAMElen = 500  # qh_FILENAMElen
comptime HASHfactor: Int32 = 2  # qh_HASHfactor
comptime MEMalign: Int32 = 8  # qh_MEMalign
comptime MEMbufsize: Int32 = 0x10000  # qh_MEMbufsize
comptime MEMinitbuf: Int32 = 0x20000  # qh_MEMinitbuf
comptime FILEstderr: UInt64 = 1  # qh_FILEstderr
comptime ASvoronoi: Int32 = 1  # qh_ASvoronoi
comptime AScentrum: Int32 = 2  # qh_AScentrum
comptime QHULL_NON_REENTRANT: Int32 = 0
comptime QHULL_QH_POINTER: Int32 = 1
comptime QHULL_COMMANDsize = 256  # sizeof(qh->qhull_command)
comptime QHULL_OPTIONSsize = 512  # sizeof(qh->qhull_options)
comptime OPTIONbufsize = 200  # char buf[200] of qh_option
comptime QHT_CLEARsize = QH_SIZE - QHMEM_SIZE - QHSTAT_SIZE  # sizeof(qhT)-sizeof(qhmemT)-sizeof(qhstatT)
comptime VERTEXT_SIZE = 48  # sizeof(vertexT)
comptime RIDGET_SIZE = 32  # sizeof(ridgeT)
comptime MERGET_SIZE = 72  # sizeof(mergeT)
comptime FACETT_SIZE = 120  # sizeof(facetT)

# qh_PRINT
comptime PRINTnone: Int32 = qh_PRINTnone
comptime PRINTarea: Int32 = 1
comptime PRINTaverage: Int32 = 2
comptime PRINTcoplanars: Int32 = 3
comptime PRINTcentrums: Int32 = 4
comptime PRINTfacets: Int32 = 5
comptime PRINTfacets_xridge: Int32 = 6
comptime PRINTgeom: Int32 = 7
comptime PRINTids: Int32 = 8
comptime PRINTinner: Int32 = 9
comptime PRINTneighbors: Int32 = 10
comptime PRINTnormals: Int32 = 11
comptime PRINTouter: Int32 = 12
comptime PRINTmaple: Int32 = 13
comptime PRINTincidences: Int32 = 14
comptime PRINTmathematica: Int32 = 15
comptime PRINTmerges: Int32 = 16
comptime PRINToff: Int32 = 17
comptime PRINToptions: Int32 = 18
comptime PRINTpointintersect: Int32 = 19
comptime PRINTpointnearest: Int32 = 20
comptime PRINTpoints: Int32 = 21
comptime PRINTqhull: Int32 = 22
comptime PRINTsize: Int32 = 23
comptime PRINTsummary: Int32 = qh_PRINTsummary
comptime PRINTtriangles: Int32 = 25
comptime PRINTvertices: Int32 = 26
comptime PRINTvneighbors: Int32 = 27
comptime PRINTextremes: Int32 = 28



# --- helpers ---

@inline(.always)
def c_(text: StaticString) -> UInt8:
    """The one byte of an ASCII character."""
    return text.as_bytes()[0]


@inline(.always)
def ch(s: Ref[UInt8]) -> UInt8:
    return s[]


@inline(.always)
def sch(s: Ref[UInt8]) -> Int64:
    """(int)*s: char is signed."""
    return Int64(Int8(s[]))


@inline(.always)
def isspace(c: UInt8) -> Bool:
    return external_call["isspace", Int32](Int32(c)) != 0


@inline(.always)
def isdigit(c: UInt8) -> Bool:
    return external_call["isdigit", Int32](Int32(c)) != 0


@inline(.always)
def isupper(c: UInt8) -> Bool:
    return external_call["isupper", Int32](Int32(c)) != 0


@inline(.always)
def islower(c: UInt8) -> Bool:
    return external_call["islower", Int32](Int32(c)) != 0


@inline(.always)
def isalpha(c: UInt8) -> Bool:
    return external_call["isalpha", Int32](Int32(c)) != 0


@inline(.always)
def toupper(c: UInt8) -> UInt8:
    return UInt8(external_call["toupper", Int32](Int32(c)))


@inline(.always)
def strtod_s(mut s: Ref[UInt8]) -> Float64:
    """qh_strtod(s, &s)."""
    var endp = s
    var value = strtod(s, endp)
    s = endp
    return value


@inline(.always)
def strtod_t(s: Ref[UInt8], mut t: Ref[UInt8]) -> Float64:
    """qh_strtod(s, &t)."""
    var endp = s
    var value = strtod(s, endp)
    t = endp
    return value


@inline(.always)
def strtol_s(mut s: Ref[UInt8]) -> Int32:
    """qh_strtol(s, &s)."""
    var endp = s
    var value = strtol(s, endp)
    s = endp
    return value


@inline(.always)
def strtol_t(s: Ref[UInt8], mut t: Ref[UInt8]) -> Int32:
    """qh_strtol(s, &t)."""
    var endp = s
    var value = strtol(s, endp)
    t = endp
    return value


@inline(.always)
def real_at(array: UInt64, k: Int32) -> Ref[Float64]:
    return array + Int(k)


# --- global_r.c ---

def appendprint(qh: Ref[QhT], format: Int32):
    """qh_appendprint: appends format to qh.PRINTout unless already defined."""
    for i in range(Int(qh_PRINTEND)):
        var current = qh[].PRINTout[i]
        if current == format and format != PRINTqhull:
            break
        if not current:
            qh[].PRINTout[i] = format
            break


def checkflags(qh: Ref[QhT], command: Ref[UInt8], hiddenflags: Ref[UInt8]) raises QhullFailure:
    """qh_checkflags: errors if command contains hiddenflags (space-delimited, starts and ends with a space)."""
    var s = command
    var t = Ref[UInt8]()
    var chkkey = Array[UInt8, 4](fill=c_(" "))  # "   ": one character options ('s')
    var chkopt = Array[UInt8, 5](fill=c_(" "))  # "    ": two character options ('Ta')
    var chkopt2 = Array[UInt8, 6](fill=c_(" "))  # "     ": three character options ('Q12')
    chkkey[3] = 0
    chkopt[4] = 0
    chkopt2[5] = 0
    var waserr = False
    if hiddenflags[] != c_(" ") or hiddenflags[Int(strlen(hiddenflags)) - 1] != c_(" "):
        fprintf(qh, 6026, ferr(qh).address, cformat("qhull internal error (qh_checkflags): hiddenflags must start and end with a space: \"%s\"\n"), hiddenflags.address)
        errexit(qh, qh_ERRqhull)
    if external_call["strpbrk", UInt64](hiddenflags, cstr(",\n\r\t")):
        fprintf(qh, 6027, ferr(qh).address, cformat("qhull internal error (qh_checkflags): hiddenflags contains commas, newlines, or tabs: \"%s\"\n"), hiddenflags.address)
        errexit(qh, qh_ERRqhull)
    while s[] and not isspace(s[]):  # skip program name
        s += 1
    while s[]:
        while s[] and isspace(s[]):
            s += 1
        if s[] == c_("-"):
            s += 1
        if not s[]:
            break
        var key = s[]
        s += 1
        var chkerr = 0  # NULL, else the length of the checked option string (4, 5 or 6 with the nul)
        if key == c_("T") and (s[] == c_("I") or s[] == c_("O")):  # TI or TO 'file name'
            s += 1
            s = skipfilename(qh, s)
            continue
        chkkey[1] = key
        if external_call["strstr", UInt64](hiddenflags, Ref(to=chkkey[0])):
            chkerr = 4
        elif isupper(key):
            var opt: UInt8
            var prevopt = c_(" ")
            chkopt[1] = key
            chkopt2[1] = key
            while not chkerr and s[] and not isspace(s[]):
                opt = s[]
                s += 1
                if isalpha(opt):
                    chkopt[2] = opt
                    if external_call["strstr", UInt64](hiddenflags, Ref(to=chkopt[0])):
                        chkerr = 5
                    if prevopt != c_(" "):
                        chkopt2[2] = prevopt
                        chkopt2[3] = opt
                        if external_call["strstr", UInt64](hiddenflags, Ref(to=chkopt2[0])):
                            chkerr = 6
                elif (key == c_("Q") and isdigit(opt) and prevopt != c_("b")
                        and (prevopt == c_(" ") or islower(prevopt))):
                    if isdigit(s[]):  # Q12
                        chkopt2[2] = opt
                        chkopt2[3] = s[]
                        s += 1
                        if external_call["strstr", UInt64](hiddenflags, Ref(to=chkopt2[0])):
                            chkerr = 6
                    else:
                        chkopt[2] = opt
                        if external_call["strstr", UInt64](hiddenflags, Ref(to=chkopt[0])):
                            chkerr = 5
                else:
                    _ = strtod_t(s - 1, t)
                    if s < t:
                        s = t
                prevopt = opt
        if chkerr:
            if chkerr == 4:
                chkkey[0] = c_("'")
                chkkey[2] = c_("'")
                fprintf_option_error(qh, Ref(to=chkkey[0]))
            elif chkerr == 5:
                chkopt[0] = c_("'")
                chkopt[3] = c_("'")
                fprintf_option_error(qh, Ref(to=chkopt[0]))
            else:
                chkopt2[0] = c_("'")
                chkopt2[4] = c_("'")
                fprintf_option_error(qh, Ref(to=chkopt2[0]))
            waserr = True
    if waserr:
        errexit(qh, qh_ERRinput)


def fprintf_option_error(qh: Ref[QhT], chkerr: Ref[UInt8]) raises QhullFailure:
    """Message 6029 of qh_checkflags."""
    fprintf(qh, 6029, ferr(qh).address, cformat("qhull option error: option %s is not used with this program.\n             It may be used with qhull.\n"), chkerr.address)


def clear_outputflags(qh: Ref[QhT]):
    """qh_clear_outputflags: clears the output flags for QhullPoints."""
    qh[].ANNOTATEoutput = False
    qh[].DOintersections = False
    qh[].DROPdim = -1
    qh[].FORCEoutput = False
    qh[].GETarea = False
    qh[].GOODpoint = 0
    qh[].GOODpointp = None
    qh[].GOODthreshold = False
    qh[].GOODvertex = 0
    qh[].GOODvertexp = None
    qh[].IStracing = 0
    qh[].KEEParea = 0
    qh[].KEEPmerge = 0
    qh[].KEEPminArea = REALmax
    qh[].PRINTcentrums = False
    qh[].PRINTcoplanar = False
    qh[].PRINTdots = False
    qh[].PRINTgood = False
    qh[].PRINTinner = False
    qh[].PRINTneighbors = False
    qh[].PRINTnoplanes = False
    qh[].PRINToptions1st = False
    qh[].PRINTouter = False
    qh[].PRINTprecision = True
    qh[].PRINTridges = False
    qh[].PRINTspheres = False
    qh[].PRINTstatistics = False
    qh[].PRINTsummary = False
    qh[].PRINTtransparent = False
    qh[].SPLITthresholds = False
    qh[].TRACElevel = 0
    qh[].TRInormals = False
    qh[].USEstdout = False
    qh[].VERIFYoutput = False
    var k = qh[].input_dim + 1
    while k:  # duplicated in qh_initqhull_buffers and qh_clear_outputflags
        k -= 1
        qh[].lower_threshold[Int(k)] = -REALmax
        qh[].upper_threshold[Int(k)] = REALmax
        qh[].lower_bound[Int(k)] = -REALmax
        qh[].upper_bound[Int(k)] = REALmax
    for i in range(Int(qh_PRINTEND)):
        qh[].PRINTout[i] = PRINTnone
    if not qh[].qhull_commandsiz2:
        qh[].qhull_commandsiz2 = strlen(Ref(to=qh[].qhull_command[0]))
    else:
        qh[].qhull_command[Int(qh[].qhull_commandsiz2)] = 0
    if not qh[].qhull_optionsiz2:
        qh[].qhull_optionsiz2 = strlen(Ref(to=qh[].qhull_options[0]))
    else:
        qh[].qhull_options[Int(qh[].qhull_optionsiz2)] = 0
        qh[].qhull_optionlen = qh_OPTIONline  # start a new line


def clock(qh: Ref[QhT]) raises QhullFailure -> UInt64:
    """qh_clock: only defined for qh_CLOCKtype 2 (qh_CLOCKtype is 1)."""
    fprintf(qh, 6032, ferr(qh).address, cformat("qhull internal error (qh_clock): use qh_CLOCKtype 2 in user_r.h\n"))
    errexit(qh, qh_ERRqhull)  # never returns
    return 0


def freebuffers(qh: Ref[QhT]) raises QhullFailure:
    """qh_freebuffers: frees the global memory buffers (must match qh_initqhull_buffers)."""
    if tracing(qh, 5):
        fprintf(qh, 5001, ferr(qh).address, cformat("qh_freebuffers: freeing up global memory buffers\n"))
    # allocated by qh_initqhull_buffers
    set_free(qh, qh[].other_points)
    set_free(qh, qh[].del_vertices)
    set_free(qh, qh[].coplanarfacetset)
    var hull_dim = qh[].hull_dim
    var input_dim = qh[].input_dim
    mem_free(qh, qh[].NEARzero, hull_dim * 8)
    mem_free(qh, qh[].lower_threshold, (input_dim + 1) * 8)
    mem_free(qh, qh[].upper_threshold, (input_dim + 1) * 8)
    mem_free(qh, qh[].lower_bound, (input_dim + 1) * 8)
    mem_free(qh, qh[].upper_bound, (input_dim + 1) * 8)
    mem_free(qh, qh[].gm_matrix, (hull_dim + 1) * hull_dim * 8)
    mem_free(qh, qh[].gm_row, (hull_dim + 1) * 8)
    qh[].upper_threshold = None
    qh[].lower_threshold = None
    qh[].NEARzero = None
    qh[].upper_bound = None
    qh[].lower_bound = None
    qh[].gm_matrix = None
    qh[].gm_row = None
    if qh[].line:  # allocated by qh_readinput, freed if no error
        qh_free(qh[].line)
    if qh[].half_space:
        qh_free(qh[].half_space)
    if qh[].temp_malloc:
        qh_free(qh[].temp_malloc)
    if qh[].feasible_point:  # allocated by qh_readfeasible
        qh_free(qh[].feasible_point)
    if qh[].feasible_string:  # allocated by qh_initflags
        qh_free(qh[].feasible_string)
    qh[].feasible_string = None
    qh[].line = None
    qh[].temp_malloc = None
    qh[].feasible_point = None
    qh[].half_space = None
    # usually allocated by qh_readinput
    if qh[].first_point and qh[].POINTSmalloc:
        qh_free(qh[].first_point)
        qh[].first_point = None
    if qh[].input_points and qh[].input_malloc:  # set by qh_joggleinput
        qh_free(qh[].input_points)
        qh[].input_points = None
    if tracing(qh, 5):
        fprintf(qh, 5002, ferr(qh).address, cformat("qh_freebuffers: finished\n"))


def free_merges(qh: Ref[QhT], set: Set[Merge]) raises QhullFailure:
    """FOREACHmerge_(set) qh_memfree(qh, merge, sizeof(mergeT))."""
    for merge in set:
        mem_free(qh, merge, MERGET_SIZE)


def freebuild(qh: Ref[QhT], allmem: Bool) raises QhullFailure:
    """qh_freebuild: frees the global memory of qh_initbuild and qh_buildhull (if !allmem, not the short
    memory)."""
    # free qhT global sets first, includes references from qh_buildhull
    if tracing(qh, 5):
        fprintf(qh, 5004, ferr(qh).address, cformat("qh_freebuild: free global sets\n"))
    free_merges(qh, qh[].facet_mergeset)  # usually empty
    free_merges(qh, qh[].degen_mergeset)  # usually empty
    free_merges(qh, qh[].vertex_mergeset)  # usually empty
    qh[].facet_mergeset = None  # temp set freed by qh_settempfree_all
    qh[].degen_mergeset = None  # temp set freed by qh_settempfree_all
    qh[].vertex_mergeset = None  # temp set freed by qh_settempfree_all
    set_free(qh, qh[].hash_table)
    if tracing(qh, 5):
        fprintf(qh, 5003, ferr(qh).address, cformat("qh_freebuild: free temporary sets (qh_settempfree_all)\n"))
    set_tempfree_all(qh)
    if tracing(qh, 1):
        fprintf(qh, 1005, ferr(qh).address, cformat("qh_freebuild: free memory from qh_inithull and qh_buildhull\n"))
    if qh[].del_vertices:
        set_truncate(qh, qh[].del_vertices, 0)
    if allmem:
        while True:
            var vertex = qh[].vertex_list
            if not vertex:
                break
            if vertex[].next:
                delvertex(qh, vertex)
            else:
                mem_free(qh, vertex, VERTEXT_SIZE)  # sentinel
                qh[].vertex_list = None
                qh[].newvertex_list = None
                break
    elif qh[].VERTEXneighbors:
        var vertex = qh[].vertex_list
        while vertex and vertex[].next:
            set_freelong(qh, vertex[].neighbors)
            vertex = vertex[].next
    qh[].VERTEXneighbors = False
    qh[].GOODclosest = None
    if allmem:
        var facet = qh[].facet_list
        while facet and facet[].next:
            var ridges = facet[].ridges
            if ridges:
                for ridge in ridges:
                    ridge[].put(Ridge.SEEN, False)
            facet = facet[].next
        while True:
            facet = qh[].facet_list
            if not facet:
                break
            if (not facet[].has(Facet.NEWFACET) or not qh[].NEWtentative
                    or set_size(qh, facet[].ridges) > 1):  # skip tentative horizon ridges
                if tracing(qh, 4):
                    fprintf(qh, 4095, ferr(qh).address, cformat("qh_freebuild: delete the previously-seen ridges of f%d\n"), Int32(facet[].id))
                var ridges = facet[].ridges
                if ridges:
                    for ridge in ridges:
                        if ridge[].has(Ridge.SEEN):
                            delridge(qh, ridge)
                        else:
                            ridge[].put(Ridge.SEEN, True)
            set_free(qh, facet[].outsideset)
            set_free(qh, facet[].coplanarset)
            set_free(qh, facet[].neighbors)
            set_free(qh, facet[].ridges)
            set_free(qh, facet[].vertices)
            if facet[].next:
                delfacet(qh, facet)
            else:
                mem_free(qh, facet, FACETT_SIZE)
                qh[].facet_list = None
                qh[].newfacet_list = None
                qh[].visible_list = None
    else:
        var freeall = True
        if larger_quick(qh, qh[].hull_dim + 1)[0]:
            freeall = False
        var facet = qh[].facet_list
        while facet and facet[].next:
            set_freelong(qh, facet[].outsideset)
            set_freelong(qh, facet[].coplanarset)
            if not facet[].has(Facet.SIMPLICIAL) or freeall:
                set_freelong(qh, facet[].neighbors)
                set_freelong(qh, facet[].ridges)
                set_freelong(qh, facet[].vertices)
            facet = facet[].next
    # qh internal constants
    mem_free(qh, qh[].interior_point, qh[].normal_size)
    qh[].interior_point = None


def freeqhull_impl[recoverable: Bool](qh: Ref[QhT], allmem: Bool) raises QhullFailure:
    qh[].NOerrexit = NATIVE_CLEANUP_BOUNDARY if recoverable else CBool(True)
    if tracing(qh, 1):
        fprintf(qh, 1006, ferr(qh).address, cformat("qh_freeqhull: free global memory\n"))
    freebuild(qh, allmem)
    freebuffers(qh)
    if tracing(qh, 1):
        fprintf(qh, 1061, ferr(qh).address, cformat("qh_freeqhull: clear qhT except for qh.qhmem and qh.qhstat\n"))
    # memset is the same in qh_freeqhull() and qh_initqhull_start2()
    _ = external_call["memset", UInt64](qh, Int32(0), UInt64(QHT_CLEARsize))
    qh[].NOerrexit = True


def freeqhull(qh: Ref[QhT], allmem: Bool) raises QhullFailure:
    """Preserve upstream C cleanup and error-boundary semantics."""
    freeqhull_impl[False](qh, allmem)


def freeqhull_native(qh: Ref[QhT], allmem: Bool) raises QhullFailure:
    freeqhull_impl[True](qh, allmem)


def init_A(qh: Ref[QhT], infile: Ref[NoneType], outfile: Ref[NoneType], errfile: Ref[NoneType], argc: Int32, argv: Ref[Ref[UInt8]]) raises QhullFailure:
    """qh_init_A: initializes memory and stdio files and qh.qhull_command from argc/argv."""
    mem_init(qh, errfile)
    initqhull_start(qh, infile, outfile, errfile)
    init_qhull_command(qh, argc, argv)


def init_B(qh: Ref[QhT], points: Ref[Float64], numpoints: Int32, dim: Int32, ismalloc: Bool) raises QhullFailure:
    """qh_init_B: initializes the globals for the points and projects, scales and rotates the input."""
    initqhull_globals(qh, points, numpoints, dim, ismalloc)
    if qh[].qhmem.LASTsize == 0:
        initqhull_mem(qh)
    # mem_r.c and qset_r.c are initialized
    initqhull_buffers(qh)
    initthresholds(qh, Ref(to=qh[].qhull_command[0]))
    if qh[].PROJECTinput or (qh[].DELAUNAY and qh[].PROJECTdelaunay):
        projectinput(qh)
    if qh[].SCALEinput:
        scaleinput(qh)
    if qh[].ROTATErandom >= 0:
        randommatrix(qh, qh[].gm_matrix, qh[].hull_dim, qh[].gm_row)
        if qh[].DELAUNAY:
            var lastk = qh[].hull_dim - 1
            var gm_row = qh[].gm_row
            for k in range(Int(lastk)):
                gm_row[k][Int(lastk)] = 0.0
                gm_row[Int(lastk)][Int(Int32(k))] = 0.0
            gm_row[Int(lastk)][Int(lastk)] = 1.0
        _ = gram_schmidt(qh, qh[].hull_dim, qh[].gm_row)
        rotateinput(qh, qh[].gm_row)


def init_qhull_command(qh: Ref[QhT], argc: Int32, argv: Ref[Ref[UInt8]]) raises QhullFailure:
    """qh_init_qhull_command: qh.qhull_command from argc/argv (qh_exit if it is too short)."""
    if not argv_to_command(argc, argv, Ref(to=qh[].qhull_command[0]), Int32(QHULL_COMMANDsize)):
        # Assumes qh.ferr is defined.
        fprintf(qh, 6033, ferr(qh).address, cformat("qhull input error: more than %d characters in command line.\n"), Int32(QHULL_COMMANDsize))
        qh_exit(qh_ERRinput)  # error reported, can not use qh_errexit


def initflags(qh: Ref[QhT], command: Ref[UInt8]) raises QhullFailure:
    """qh_initflags: sets the flags and constants of the options in command (ignores the first word)."""
    var s = command
    var t = command + Int(strlen(command))  # C leaves t undefined until a qh_strtod/qh_strtol sets it
    var lastwarning = Ref[UInt8]()
    var isgeom = False
    if qh[].NOerrexit:
        fprintf(qh, 6245, ferr(qh).address, cformat("qhull internal error (qh_initflags): qh.NOerrexit was not cleared before calling qh_initflags().  It should be cleared after setjmp().  Exit qhull.\n"))
        qh_exit(qh_ERRqhull)
    var qhull_command = Ref(to=qh[].qhull_command[0])
    if command.address <= qhull_command.address or command.address > (qhull_command + QHULL_COMMANDsize).address:
        if command != qhull_command:
            qhull_command[] = 0
            _ = external_call["strncat", UInt64](qhull_command, command,
                                                 UInt64(QHULL_COMMANDsize) - UInt64(Int(strlen(qhull_command))) - 1)
        while s[] and not isspace(s[]):  # skip program name
            s += 1
    while s[]:
        while s[] and isspace(s[]):
            s += 1
        if s[] == c_("-"):
            s += 1
        if not s[]:
            break
        var prev_s = s
        var key = s[]
        s += 1
        if key == c_("d"):
            option(qh, "delaunay")
            qh[].DELAUNAY = True
        elif key == c_("f"):
            option(qh, "facets")
            appendprint(qh, PRINTfacets)
        elif key == c_("i"):
            option(qh, "incidence")
            appendprint(qh, PRINTincidences)
        elif key == c_("m"):
            option(qh, "mathematica")
            appendprint(qh, PRINTmathematica)
        elif key == c_("n"):
            option(qh, "normals")
            appendprint(qh, PRINTnormals)
        elif key == c_("o"):
            option(qh, "offFile")
            appendprint(qh, PRINToff)
        elif key == c_("p"):
            option(qh, "points")
            appendprint(qh, PRINTpoints)
        elif key == c_("s"):
            option(qh, "summary")
            qh[].PRINTsummary = True
        elif key == c_("v"):
            option(qh, "voronoi")
            qh[].VORONOI = True
            qh[].DELAUNAY = True
        elif key == c_("A"):
            if not isdigit(s[]) and s[] != c_(".") and s[] != c_("-"):
                fprintf(qh, 7002, ferr(qh).address, cformat("qhull input warning: no maximum cosine angle given for option 'An'.  A1.0 is coplanar\n"))
                lastwarning = s - 1
            else:
                if s[] == c_("-"):
                    qh[].premerge_cos = -strtod_s(s)
                    option(qh, "Angle-premerge-", r=qh[].premerge_cos)
                    qh[].PREmerge = True
                else:
                    qh[].postmerge_cos = strtod_s(s)
                    option(qh, "Angle-postmerge", r=qh[].postmerge_cos)
                    qh[].POSTmerge = True
                qh[].MERGING = True
        elif key == c_("C"):
            if not isdigit(s[]) and s[] != c_(".") and s[] != c_("-"):
                fprintf(qh, 7003, ferr(qh).address, cformat("qhull input warning: no centrum radius given for option 'Cn'\n"))
                lastwarning = s - 1
            else:
                if s[] == c_("-"):
                    qh[].premerge_centrum = -strtod_s(s)
                    option(qh, "Centrum-premerge-", r=qh[].premerge_centrum)
                    qh[].PREmerge = True
                else:
                    qh[].postmerge_centrum = strtod_s(s)
                    option(qh, "Centrum-postmerge", r=qh[].postmerge_centrum)
                    qh[].POSTmerge = True
                qh[].MERGING = True
        elif key == c_("E"):
            if s[] == c_("-"):
                fprintf(qh, 6363, ferr(qh).address, cformat("qhull option error: expecting a positive number for maximum roundoff 'En'.  Got '%s'\n"), (s - 1).address)
                errexit(qh, qh_ERRinput)
            elif not isdigit(s[]):
                fprintf(qh, 7005, ferr(qh).address, cformat("qhull option warning: no maximum roundoff given for option 'En'\n"))
                lastwarning = s - 1
            else:
                qh[].DISTround = strtod_s(s)
                option(qh, "Distance-roundoff", r=qh[].DISTround)
                qh[].SETroundoff = True
        elif key == c_("H"):
            var start = s
            qh[].HALFspace = True
            _ = strtod_t(s, t)
            while t > s:
                if t[] and not isspace(t[]):
                    if t[] == c_(","):
                        t += 1
                    else:
                        fprintf(qh, 6364, ferr(qh).address, cformat("qhull option error: expecting 'Hn,n,n,...' for feasible point of halfspace intersection. Got '%s'\n"), (start - 1).address)
                        errexit(qh, qh_ERRinput)
                s = t
                _ = strtod_t(s, t)
            if start < t:
                var feasible = external_call["calloc", Ref[UInt8]](t.address - start.address + 1, UInt64(1))
                qh[].feasible_string = feasible
                if not feasible:
                    fprintf(qh, 6034, ferr(qh).address, cformat("qhull error: insufficient memory for 'Hn,n,n'\n"))
                    errexit(qh, qh_ERRmem)
                _ = external_call["strncpy", UInt64](feasible, start, t.address - start.address)
                option(qh, "Halfspace-about")
                option(qh, qh[].feasible_string)
            else:
                option(qh, "Halfspace")
        elif key == c_("R"):
            if not isdigit(s[]):
                fprintf(qh, 7007, ferr(qh).address, cformat("qhull option warning: missing random perturbation for option 'Rn'\n"))
                lastwarning = s - 1
            else:
                qh[].RANDOMfactor = strtod_s(s)
                option(qh, "Random-perturb", r=qh[].RANDOMfactor)
                qh[].RANDOMdist = True
        elif key == c_("V"):
            if not isdigit(s[]) and s[] != c_("-"):
                fprintf(qh, 7008, ferr(qh).address, cformat("qhull option warning: missing visible distance for option 'Vn'\n"))
                lastwarning = s - 1
            else:
                qh[].MINvisible = strtod_s(s)
                option(qh, "Visible", r=qh[].MINvisible)
        elif key == c_("U"):
            if not isdigit(s[]) and s[] != c_("-"):
                fprintf(qh, 7009, ferr(qh).address, cformat("qhull option warning: missing coplanar distance for option 'Un'\n"))
                lastwarning = s - 1
            else:
                qh[].MAXcoplanar = strtod_s(s)
                option(qh, "U-coplanar", r=qh[].MAXcoplanar)
        elif key == c_("W"):
            if s[] == c_("-"):
                fprintf(qh, 6365, ferr(qh).address, cformat("qhull option error: expecting a positive number for outside width 'Wn'.  Got '%s'\n"), (s - 1).address)
                errexit(qh, qh_ERRinput)
            elif not isdigit(s[]):
                fprintf(qh, 7011, ferr(qh).address, cformat("qhull option warning: missing outside width for option 'Wn'\n"))
                lastwarning = s - 1
            else:
                qh[].MINoutside = strtod_s(s)
                option(qh, "W-outside", r=qh[].MINoutside)
                qh[].APPROXhull = True
        # ************  sub menus ***************
        elif key == c_("F"):
            initflags_F(qh, s, lastwarning)
        elif key == c_("G"):
            isgeom = True
            appendprint(qh, PRINTgeom)
            initflags_G(qh, s, lastwarning)
        elif key == c_("P"):
            initflags_P(qh, s, lastwarning)
        elif key == c_("Q"):
            initflags_Q(qh, s, t, lastwarning)
        elif key == c_("T"):
            initflags_T(qh, s, t, lastwarning)
        else:
            fprintf(qh, 7094, ferr(qh).address, cformat("qhull option warning: unknown option '%c'(%x)\n"), Int32(sch(s - 1)), UInt32(sch(s - 1)))
            lastwarning = s - 2
        if s - 1 == prev_s and s[] and not isspace(s[]):
            fprintf(qh, 7036, ferr(qh).address, cformat("qhull option warning: missing space after option '%c'(%x), reserved for sub-options, ignoring '%c' options to next space\n"), Int32(sch(prev_s)), UInt32(sch(prev_s)), Int32(sch(prev_s)))
            lastwarning = s - 1
            while s[] and not isspace(s[]):
                s += 1
    if qh[].STOPcone and qh[].JOGGLEmax < REALmax / 2:
        fprintf(qh, 7078, ferr(qh).address, cformat("qhull option warning: 'TCn' (stopCone) ignored when used with 'QJn' (joggle)\n"))
        lastwarning = command
    if isgeom and not qh[].FORCEoutput and qh[].PRINTout[Int(1)]:
        fprintf(qh, 7037, ferr(qh).address, cformat("qhull option warning: additional output formats ('Fc',etc.) are not compatible with Geomview ('G').  Use option 'Po' to override\n"))
        lastwarning = command
    if lastwarning and not qh[].ALLOWwarning:
        fprintf(qh, 6035, ferr(qh).address, cformat("qhull option error: see previous warnings, use 'Qw' to override: '%s' (last offset %d)\n"), command.address, Int32(truncate_offset(lastwarning.address - command.address)))
        errexit(qh, qh_ERRinput)
    if tracing(qh, 4):
        fprintf(qh, 4093, ferr(qh).address, cformat("qh_initflags: option flags initialized\n"))
    # set derived values in qh_initqhull_globals


@inline(.always)
def truncate_offset(offset: UInt64) -> Int32:
    return Int32(Int64(offset))


def skip_option(qh: Ref[QhT], mut s: Ref[UInt8]):
    """while (*++s && !isspace(*s)): skip to the next space after an unknown sub-option."""
    s += 1
    while s[] and not isspace(s[]):
        s += 1


def initflags_F(qh: Ref[QhT], mut s: Ref[UInt8], mut lastwarning: Ref[UInt8]) raises QhullFailure:
    """The 'F' output options of qh_initflags."""
    while s[] and not isspace(s[]):
        var key = s[]
        s += 1
        if key == c_("a"):
            option(qh, "Farea")
            appendprint(qh, PRINTarea)
            qh[].GETarea = True
        elif key == c_("A"):
            option(qh, "FArea-total")
            qh[].GETarea = True
        elif key == c_("c"):
            option(qh, "Fcoplanars")
            appendprint(qh, PRINTcoplanars)
        elif key == c_("C"):
            option(qh, "FCentrums")
            appendprint(qh, PRINTcentrums)
        elif key == c_("d"):
            option(qh, "Fd-cdd-in")
            qh[].CDDinput = True
        elif key == c_("D"):
            option(qh, "FD-cdd-out")
            qh[].CDDoutput = True
        elif key == c_("F"):
            option(qh, "FFacets-xridge")
            appendprint(qh, PRINTfacets_xridge)
        elif key == c_("i"):
            option(qh, "Finner")
            appendprint(qh, PRINTinner)
        elif key == c_("I"):
            option(qh, "FIDs")
            appendprint(qh, PRINTids)
        elif key == c_("m"):
            option(qh, "Fmerges")
            appendprint(qh, PRINTmerges)
        elif key == c_("M"):
            option(qh, "FMaple")
            appendprint(qh, PRINTmaple)
        elif key == c_("n"):
            option(qh, "Fneighbors")
            appendprint(qh, PRINTneighbors)
        elif key == c_("N"):
            option(qh, "FNeighbors-vertex")
            appendprint(qh, PRINTvneighbors)
        elif key == c_("o"):
            option(qh, "Fouter")
            appendprint(qh, PRINTouter)
        elif key == c_("O"):
            if qh[].PRINToptions1st:
                option(qh, "FOptions")
                appendprint(qh, PRINToptions)
            else:
                qh[].PRINToptions1st = True
        elif key == c_("p"):
            option(qh, "Fpoint-intersect")
            appendprint(qh, PRINTpointintersect)
        elif key == c_("P"):
            option(qh, "FPoint-nearest")
            appendprint(qh, PRINTpointnearest)
        elif key == c_("Q"):
            option(qh, "FQhull")
            appendprint(qh, PRINTqhull)
        elif key == c_("s"):
            option(qh, "Fsummary")
            appendprint(qh, PRINTsummary)
        elif key == c_("S"):
            option(qh, "FSize")
            appendprint(qh, PRINTsize)
            qh[].GETarea = True
        elif key == c_("t"):
            option(qh, "Ftriangles")
            appendprint(qh, PRINTtriangles)
        elif key == c_("v"):
            # option set in qh_initqhull_globals
            appendprint(qh, PRINTvertices)
        elif key == c_("V"):
            option(qh, "FVertex-average")
            appendprint(qh, PRINTaverage)
        elif key == c_("x"):
            option(qh, "Fxtremes")
            appendprint(qh, PRINTextremes)
        else:
            s -= 1
            fprintf(qh, 7012, ferr(qh).address, cformat("qhull option warning: unknown 'F' output option 'F%c', skip to next space\n"), Int32(sch(s)))
            lastwarning = s - 1
            skip_option(qh, s)


def initflags_G(qh: Ref[QhT], mut s: Ref[UInt8], mut lastwarning: Ref[UInt8]) raises QhullFailure:
    """The 'G' Geomview options of qh_initflags."""
    while s[] and not isspace(s[]):
        var key = s[]
        s += 1
        if key == c_("a"):
            option(qh, "Gall-points")
            qh[].PRINTdots = True
        elif key == c_("c"):
            option(qh, "Gcentrums")
            qh[].PRINTcentrums = True
        elif key == c_("h"):
            option(qh, "Gintersections")
            qh[].DOintersections = True
        elif key == c_("i"):
            option(qh, "Ginner")
            qh[].PRINTinner = True
        elif key == c_("n"):
            option(qh, "Gno-planes")
            qh[].PRINTnoplanes = True
        elif key == c_("o"):
            option(qh, "Gouter")
            qh[].PRINTouter = True
        elif key == c_("p"):
            option(qh, "Gpoints")
            qh[].PRINTcoplanar = True
        elif key == c_("r"):
            option(qh, "Gridges")
            qh[].PRINTridges = True
        elif key == c_("t"):
            option(qh, "Gtransparent")
            qh[].PRINTtransparent = True
        elif key == c_("v"):
            option(qh, "Gvertices")
            qh[].PRINTspheres = True
        elif key == c_("D"):
            if not isdigit(s[]):
                fprintf(qh, 7004, ferr(qh).address, cformat("qhull option warning: missing dimension for option 'GDn'\n"))
                lastwarning = s - 2
            else:
                if qh[].DROPdim >= 0:
                    fprintf(qh, 7013, ferr(qh).address, cformat("qhull option warning: can only drop one dimension.  Previous 'GD%d' ignored\n"), Int32(qh[].DROPdim))
                    lastwarning = s - 2
                qh[].DROPdim = strtol_s(s)
                option(qh, "GDrop-dim", i=qh[].DROPdim)
        else:
            s -= 1
            fprintf(qh, 7014, ferr(qh).address, cformat("qhull option warning: unknown 'G' geomview option 'G%c', skip to next space\n"), Int32(sch(s)))
            lastwarning = s - 1
            skip_option(qh, s)


def initflags_P(qh: Ref[QhT], mut s: Ref[UInt8], mut lastwarning: Ref[UInt8]) raises QhullFailure:
    """The 'P' print options of qh_initflags."""
    while s[] and not isspace(s[]):
        var key = s[]
        s += 1
        if key == c_("d") or key == c_("D"):  # see qh_initthresholds()
            var i = strtol_s(s)
            var r: Float64 = 0
            if s[] == c_(":"):
                s += 1
                r = strtod_s(s)
            if key == c_("d"):
                option(qh, "Pdrop-facets-dim-less", i, r)
            else:
                option(qh, "PDrop-facets-dim-more", i, r)
        elif key == c_("g"):
            option(qh, "Pgood-facets")
            qh[].PRINTgood = True
        elif key == c_("G"):
            option(qh, "PGood-facet-neighbors")
            qh[].PRINTneighbors = True
        elif key == c_("o"):
            option(qh, "Poutput-forced")
            qh[].FORCEoutput = True
        elif key == c_("p"):
            option(qh, "Pprecision-ignore")
            qh[].PRINTprecision = False
        elif key == c_("A"):
            if not isdigit(s[]):
                fprintf(qh, 7006, ferr(qh).address, cformat("qhull option warning: missing facet count for keep area option 'PAn'\n"))
                lastwarning = s - 2
            else:
                qh[].KEEParea = strtol_s(s)
                option(qh, "PArea-keep", i=qh[].KEEParea)
                qh[].GETarea = True
        elif key == c_("F"):
            if not isdigit(s[]):
                fprintf(qh, 7010, ferr(qh).address, cformat("qhull option warning: missing facet area for option 'PFn'\n"))
                lastwarning = s - 2
            else:
                qh[].KEEPminArea = strtod_s(s)
                option(qh, "PFacet-area-keep", r=qh[].KEEPminArea)
                qh[].GETarea = True
        elif key == c_("M"):
            if not isdigit(s[]):
                fprintf(qh, 7090, ferr(qh).address, cformat("qhull option warning: missing merge count for option 'PMn'\n"))
                lastwarning = s - 2
            else:
                qh[].KEEPmerge = strtol_s(s)
                option(qh, "PMerge-keep", i=qh[].KEEPmerge)
        else:
            s -= 1
            fprintf(qh, 7015, ferr(qh).address, cformat("qhull option warning: unknown 'P' print option 'P%c', skip to next space\n"), Int32(sch(s)))
            lastwarning = s - 1
            skip_option(qh, s)


def initflags_Qbound(qh: Ref[QhT], mut s: Ref[UInt8], mut t: Ref[UInt8], key: UInt8, mut lastproject: Int32) raises QhullFailure:
    """Options 'Qbk', 'QBk', 'QbB' and 'Qbb' of qh_initflags (the bounds are set by qh_initthresholds)."""
    if key == c_("b") and s[] == c_("B"):
        s += 1
        var r = qh_DEFAULTbox
        qh[].SCALEinput = True
        option(qh, "QbBound-unit-box", r=r)
        return
    if key == c_("b") and s[] == c_("b"):
        s += 1
        qh[].SCALElast = True
        option(qh, "Qbbound-last")
        return
    var k = strtol_s(s)
    var r = 0.0
    var wasproject = False
    if s[] == c_(":"):
        s += 1
        r = strtod_s(s)
        if r == 0.0:
            t = s  # need true dimension for memory allocation
            while t[] and not isspace(t[]):
                var c = t[]
                t += 1
                if toupper(c) != c_("B"):
                    continue
                if k != strtol_s(t):
                    continue
                var colon = t[]
                t += 1
                if colon != c_(":"):
                    continue
                if strtod_s(t) == 0.0:
                    qh[].PROJECTinput = qh[].PROJECTinput + 1
                    if tracing(qh, 2):
                        fprintf(qh, 2004, ferr(qh).address, cformat("qh_initflags: project dimension %d\n"), Int32(k))
                    option(qh, "Qb-project-dim", i=k)
                    wasproject = True
                    lastproject = k
                    break
    if not wasproject:
        if lastproject == k and r == 0.0:
            lastproject = -1  # doesn't catch all possible sequences
        elif key == c_("b"):
            qh[].SCALEinput = True
            if r == 0.0:
                r = -qh_DEFAULTbox
            option(qh, "Qbound-dim-low", k, r)
        else:
            qh[].SCALEinput = True
            if r == 0.0:
                r = qh_DEFAULTbox
            option(qh, "QBound-dim-high", k, r)


def initflags_Q1(qh: Ref[QhT], mut s: Ref[UInt8], mut lastwarning: Ref[UInt8]) raises QhullFailure:
    """Options 'Q1' and 'Q1n' of qh_initflags."""
    if not isdigit(s[]):
        option(qh, "Q1-angle-merge")
        qh[].ANGLEmerge = True
        return
    var key = s[]
    s += 1
    if key == c_("0"):
        option(qh, "Q10-no-narrow")
        qh[].NOnarrow = True
    elif key == c_("1"):
        option(qh, "Q11-trinormals Qtriangulate")
        qh[].TRInormals = True
        qh[].TRIangulate = True
    elif key == c_("2"):
        option(qh, "Q12-allow-wide")
        qh[].ALLOWwide = True
    elif key == c_("4"):
        option(qh, "Q14-merge-pinched-vertices")
        qh[].MERGEpinched = True
    elif key == c_("7"):
        option(qh, "Q17-check-duplicates")
        qh[].CHECKduplicates = True
    else:
        s -= 1
        fprintf(qh, 7016, ferr(qh).address, cformat("qhull option warning: unknown 'Q' qhull option 'Q1%c', skip to next space\n"), Int32(sch(s)))
        lastwarning = s - 1
        skip_option(qh, s)


def initflags_Q(qh: Ref[QhT], mut s: Ref[UInt8], mut t: Ref[UInt8], mut lastwarning: Ref[UInt8]) raises QhullFailure:
    """The 'Q' qhull options of qh_initflags."""
    var lastproject: Int32 = -1
    while s[] and not isspace(s[]):
        var key = s[]
        s += 1
        if key == c_("a"):
            option(qh, "Qallow-short")
            qh[].ALLOWshort = True
        elif key == c_("b") or key == c_("B"):  # handled by qh_initthresholds
            initflags_Qbound(qh, s, t, key, lastproject)
        elif key == c_("c"):
            option(qh, "Qcoplanar-keep")
            qh[].KEEPcoplanar = True
        elif key == c_("f"):
            option(qh, "Qfurthest-outside")
            qh[].BESToutside = True
        elif key == c_("g"):
            option(qh, "Qgood-facets-only")
            qh[].ONLYgood = True
        elif key == c_("i"):
            option(qh, "Qinterior-keep")
            qh[].KEEPinside = True
        elif key == c_("m"):
            option(qh, "Qmax-outside-only")
            qh[].ONLYmax = True
        elif key == c_("r"):
            option(qh, "Qrandom-outside")
            qh[].RANDOMoutside = True
        elif key == c_("s"):
            option(qh, "Qsearch-initial-simplex")
            qh[].ALLpoints = True
        elif key == c_("t"):
            option(qh, "Qtriangulate")
            qh[].TRIangulate = True
        elif key == c_("T"):
            option(qh, "QTestPoints")
            if not isdigit(s[]):
                fprintf(qh, 7091, ferr(qh).address, cformat("qhull option warning: missing number of test points for option 'QTn'\n"))
                lastwarning = s - 2
            else:
                qh[].TESTpoints = strtol_s(s)
                option(qh, "QTestPoints", i=qh[].TESTpoints)
        elif key == c_("u"):
            option(qh, "QupperDelaunay")
            qh[].UPPERdelaunay = True
        elif key == c_("v"):
            option(qh, "Qvertex-neighbors-convex")
            qh[].TESTvneighbors = True
        elif key == c_("x"):
            option(qh, "Qxact-merge")
            qh[].MERGEexact = True
        elif key == c_("z"):
            option(qh, "Qz-infinity-point")
            qh[].ATinfinity = True
        elif key == c_("0"):
            option(qh, "Q0-no-premerge")
            qh[].NOpremerge = True
        elif key == c_("1"):
            initflags_Q1(qh, s, lastwarning)
        elif key == c_("2") or key == c_("3"):
            if key == c_("2"):
                option(qh, "Q2-no-merge-independent")
                qh[].MERGEindependent = False
            else:
                option(qh, "Q3-no-merge-vertices")
                qh[].MERGEvertices = False
            # LABELcheckdigit
            if isdigit(s[]):
                fprintf(qh, 7017, ferr(qh).address, cformat("qhull option warning: can not follow '1', '2', or '3' with a digit.  'Q%c%c' skipped\n"), Int32(sch(s - 1)), Int32(sch(s)))
                lastwarning = s - 2
                s += 1
        elif key == c_("4"):
            option(qh, "Q4-avoid-old-into-new")
            qh[].AVOIDold = True
        elif key == c_("5"):
            option(qh, "Q5-no-check-outer")
            qh[].SKIPcheckmax = True
        elif key == c_("6"):
            option(qh, "Q6-no-concave-merge")
            qh[].SKIPconvex = True
        elif key == c_("7"):
            option(qh, "Q7-no-breadth-first")
            qh[].VIRTUALmemory = True
        elif key == c_("8"):
            option(qh, "Q8-no-near-inside")
            qh[].NOnearinside = True
        elif key == c_("9"):
            option(qh, "Q9-pick-furthest")
            qh[].PICKfurthest = True
        elif key == c_("G"):
            var i = strtol_t(s, t)
            if qh[].GOODpoint:
                fprintf(qh, 7018, ferr(qh).address, cformat("qhull option warning: good point already defined for option 'QGn'.  Ignored\n"))
                lastwarning = s - 2
            elif s == t:
                fprintf(qh, 7019, ferr(qh).address, cformat("qhull option warning: missing good point id for option 'QGn'.  Ignored\n"))
                lastwarning = s - 2
            elif i < 0 or s[] == c_("-"):
                qh[].GOODpoint = i - 1
                option(qh, "QGood-if-dont-see-point", i=i)
            else:
                qh[].GOODpoint = i + 1
                option(qh, "QGood-if-see-point", i=i)
            s = t
        elif key == c_("J"):
            if not isdigit(s[]) and s[] != c_("-"):
                qh[].JOGGLEmax = 0.0
            else:
                qh[].JOGGLEmax = strtod_s(s)
                option(qh, "QJoggle", r=qh[].JOGGLEmax)
        elif key == c_("R"):
            if not isdigit(s[]) and s[] != c_("-"):
                fprintf(qh, 7020, ferr(qh).address, cformat("qhull option warning: missing random seed for option 'QRn'\n"))
                lastwarning = s - 2
            else:
                var i = strtol_s(s)
                qh[].ROTATErandom = i
                if i > 0:
                    option(qh, "QRotate-id", i=i)
                elif i < -1:
                    option(qh, "QRandom-seed", i=i)
        elif key == c_("V"):
            var i = strtol_t(s, t)
            if qh[].GOODvertex:
                fprintf(qh, 7021, ferr(qh).address, cformat("qhull option warning: good vertex already defined for option 'QVn'.  Ignored\n"))
                lastwarning = s - 2
            elif s == t:
                fprintf(qh, 7022, ferr(qh).address, cformat("qhull option warning: no good point id given for option 'QVn'.  Ignored\n"))
                lastwarning = s - 2
            elif i < 0:
                qh[].GOODvertex = i - 1
                option(qh, "QV-good-facets-not-point", i=i)
            else:
                option(qh, "QV-good-facets-point", i=i)
                qh[].GOODvertex = i + 1
            s = t
        elif key == c_("w"):
            option(qh, "Qwarn-allow")
            qh[].ALLOWwarning = True
        else:
            s -= 1
            fprintf(qh, 7023, ferr(qh).address, cformat("qhull option warning: unknown 'Q' qhull option 'Q%c', skip to next space\n"), Int32(sch(s)))
            lastwarning = s - 1
            skip_option(qh, s)


def initflags_TI(qh: Ref[QhT], mut s: Ref[UInt8]) raises QhullFailure:
    """Option 'TI file' of qh_initflags: reopens stdin."""
    while isspace(s[]):
        s += 1
    var t = skipfilename(qh, s)
    var filename = Array[UInt8, FILENAMElen](fill=0)
    copyfilename(qh, Ref(to=filename[0]), Int32(FILENAMElen), s,
                                              Int32(truncate_offset(t.address - s.address)))
    s = t
    var stdin = stdin_file()
    if not external_call["freopen", UInt64](Ref(to=filename[0]), cstr("r"), stdin):
        fprintf(qh, 6041, ferr(qh).address, cformat("qhull option error: cannot open 'TI' file \"%s\"\n"), Ref(to=filename[0]).address)
        errexit(qh, qh_ERRinput)
    else:
        option(qh, "TInput-file")
        option(qh, Ref(to=filename[0]))


def initflags_TO(qh: Ref[QhT], mut s: Ref[UInt8], mut lastwarning: Ref[UInt8]) raises QhullFailure:
    """Option 'TO file' of qh_initflags: reopens qh.fout."""
    while isspace(s[]):
        s += 1
    var t = skipfilename(qh, s)
    var filename = Array[UInt8, FILENAMElen](fill=0)
    copyfilename(qh, Ref(to=filename[0]), Int32(FILENAMElen), s,
                                              Int32(truncate_offset(t.address - s.address)))
    if not qh[].fout:
        fprintf(qh, 7092, ferr(qh).address, cformat("qhull option warning: qh.fout was not set by caller of qh_initflags.  Cannot use option 'TO' to redirect output.  Ignoring option 'TO'\n"))
        lastwarning = s - 2
    elif not external_call["freopen", UInt64](Ref(to=filename[0]), cstr("w"), qh[].fout):
        fprintf(qh, 6044, ferr(qh).address, cformat("qhull option error: cannot open file \"%s\" for writing as option 'TO'.  It is already in use or read-only\n"), Ref(to=filename[0]).address)
        errexit(qh, qh_ERRinput)
    else:
        option(qh, "TOutput-file")
        option(qh, Ref(to=filename[0]))
    s = t


def initflags_T(qh: Ref[QhT], mut s: Ref[UInt8], mut t: Ref[UInt8], mut lastwarning: Ref[UInt8]) raises QhullFailure:
    """The 'T' trace options of qh_initflags."""
    while s[] and not isspace(s[]):
        if isdigit(s[]) or s[] == c_("-"):
            qh[].IStracing = strtol_s(s)
            continue
        var key = s[]
        s += 1
        if key == c_("a"):
            option(qh, "Tannotate-output")
            qh[].ANNOTATEoutput = True
        elif key == c_("c"):
            option(qh, "Tcheck-frequently")
            qh[].CHECKfrequently = True
        elif key == c_("f"):
            option(qh, "Tflush")
            qh[].FLUSHprint = True
        elif key == c_("s"):
            option(qh, "Tstatistics")
            qh[].PRINTstatistics = True
        elif key == c_("v"):
            option(qh, "Tverify")
            qh[].VERIFYoutput = True
        elif key == c_("z"):
            if ferr(qh).address == FILEstderr:
                # The C++ interface captures the output in qh_fprint_qhull()
                option(qh, "Tz-stdout")
                qh[].USEstdout = True
            elif not qh[].fout:
                fprintf(qh, 7024, ferr(qh).address, cformat("qhull option warning: output file undefined(stdout).  Option 'Tz' ignored.\n"))
                lastwarning = s - 2
            else:
                option(qh, "Tz-stdout")
                qh[].USEstdout = True
                qh[].ferr = qh[].fout
                qh[].qhmem.ferr = qh[].fout
        elif key == c_("C"):
            if not isdigit(s[]):
                fprintf(qh, 7025, ferr(qh).address, cformat("qhull option warning: missing point id for cone for trace option 'TCn'\n"))
                lastwarning = s - 2
            else:
                var i = strtol_s(s)
                option(qh, "TCone-stop", i=i)
                qh[].STOPcone = i + 1
        elif key == c_("F"):
            if not isdigit(s[]):
                fprintf(qh, 7026, ferr(qh).address, cformat("qhull option warning: missing frequency count for trace option 'TFn'\n"))
                lastwarning = s - 2
            else:
                qh[].REPORTfreq = strtol_s(s)
                option(qh, "TFacet-log", i=qh[].REPORTfreq)
                qh[].REPORTfreq2 = qh[].REPORTfreq // 2  # for tracemerging(); REPORTfreq >= 0
        elif key == c_("I"):
            initflags_TI(qh, s)
        elif key == c_("O"):
            initflags_TO(qh, s, lastwarning)
        elif key == c_("A"):
            if not isdigit(s[]):
                fprintf(qh, 7093, ferr(qh).address, cformat("qhull option warning: missing count of added points for trace option 'TAn'\n"))
                lastwarning = s - 2
            else:
                var i = strtol_t(s, t)
                qh[].STOPadd = i + 1
                option(qh, "TA-stop-add", i=i)
            s = t
        elif key == c_("P"):
            if s[] == c_("-"):
                if s[1] == c_("1") and not isdigit(s[2]):
                    s += 2
                    qh[].TRACEpoint = qh_IDunknown  # qh_buildhull done
                    option(qh, "Trace-point", i=qh[].TRACEpoint)
                else:
                    fprintf(qh, 7100, ferr(qh).address, cformat("qhull option warning: negative point id for trace option 'TPn'.  Expecting 'TP-1' for tracing after qh_buildhull and qh_postmerge\n"))
                    lastwarning = s - 2
                    s += 1
                    while isdigit(s[]):  # skip digits
                        s += 1
            elif not isdigit(s[]):
                fprintf(qh, 7029, ferr(qh).address, cformat("qhull option warning: missing point id or -1 for trace option 'TPn'\n"))
                lastwarning = s - 2
            else:
                qh[].TRACEpoint = strtol_s(s)
                option(qh, "Trace-point", i=qh[].TRACEpoint)
        elif key == c_("M"):
            if not isdigit(s[]):
                fprintf(qh, 7030, ferr(qh).address, cformat("qhull option warning: missing merge id for trace option 'TMn'\n"))
                lastwarning = s - 2
            else:
                qh[].TRACEmerge = strtol_s(s)
                option(qh, "Trace-merge", i=qh[].TRACEmerge)
        elif key == c_("R"):
            if not isdigit(s[]):
                fprintf(qh, 7031, ferr(qh).address, cformat("qhull option warning: missing rerun count for trace option 'TRn'\n"))
                lastwarning = s - 2
            else:
                qh[].RERUN = strtol_s(s)
                option(qh, "TRerun", i=qh[].RERUN)
        elif key == c_("V"):
            var i = strtol_t(s, t)
            if s == t:
                fprintf(qh, 7032, ferr(qh).address, cformat("qhull option warning: missing furthest point id for trace option 'TVn'\n"))
                lastwarning = s - 2
            elif i < 0:
                qh[].STOPpoint = i - 1
                option(qh, "TV-stop-before-point", i=i)
            else:
                qh[].STOPpoint = i + 1
                option(qh, "TV-stop-after-point", i=i)
            s = t
        elif key == c_("W"):
            if not isdigit(s[]):
                fprintf(qh, 7033, ferr(qh).address, cformat("qhull option warning: missing max width for trace option 'TWn'\n"))
                lastwarning = s - 2
            else:
                qh[].TRACEdist = strtod_s(s)
                option(qh, "TWide-trace", r=qh[].TRACEdist)
        else:
            s -= 1
            fprintf(qh, 7034, ferr(qh).address, cformat("qhull option warning: unknown 'T' trace option 'T%c', skip to next space\n"), Int32(sch(s)))
            lastwarning = s - 2
            skip_option(qh, s)


def initqhull_buffers(qh: Ref[QhT]) raises QhullFailure:
    """qh_initqhull_buffers: allocates the global memory buffers (must match qh_freebuffers)."""
    var lastsize = qh[].qhmem.LASTsize
    var tempsize = cdiv(lastsize - SETT_SIZE, SETelemsize)
    qh[].TEMPsize = tempsize
    if tempsize <= 0 or tempsize > lastsize:
        qh[].TEMPsize = 8  # e.g., if qh_NOmem
    qh[].other_points = set_new[Float64](qh, qh[].TEMPsize)
    qh[].del_vertices = set_new[Vertex](qh, qh[].TEMPsize)
    qh[].coplanarfacetset = set_new[Facet](qh, qh[].TEMPsize)
    qh[].NEARzero = mem_alloc[Float64](qh, qh[].hull_dim * 8)
    qh[].lower_threshold = mem_alloc[Float64](qh, (qh[].input_dim + 1) * 8)
    qh[].upper_threshold = mem_alloc[Float64](qh, (qh[].input_dim + 1) * 8)
    qh[].lower_bound = mem_alloc[Float64](qh, (qh[].input_dim + 1) * 8)
    qh[].upper_bound = mem_alloc[Float64](qh, (qh[].input_dim + 1) * 8)
    var k = qh[].input_dim + 1
    while k:  # duplicated in qh_initqhull_buffers and qh_clear_outputflags
        k -= 1
        qh[].lower_threshold[Int(k)] = -REALmax
        qh[].upper_threshold[Int(k)] = REALmax
        qh[].lower_bound[Int(k)] = -REALmax
        qh[].upper_bound[Int(k)] = REALmax
    var hull_dim = qh[].hull_dim
    qh[].gm_matrix = mem_alloc[Float64](qh, (hull_dim + 1) * hull_dim * 8)
    qh[].gm_row = mem_alloc[Ref[Float64]](qh, (qh[].hull_dim + 1) * 8)


@inline(.always)
def cdiv(a: Int32, b: Int32) -> Int32:
    """a / b for int: truncates toward zero."""
    var q = a // b
    if q < 0 and q * b != a:
        q += 1
    return q


def initqhull_globals(qh: Ref[QhT], points: Ref[Float64], numpoints: Int32, dim: Int32, ismalloc: Bool) raises QhullFailure:
    """qh_initqhull_globals: initializes the globals for the points, checks and derives the option flags and
    seeds the random numbers."""
    var extra: Int32 = 0
    if tracing(qh, 0):
        fprintf(qh, 13, ferr(qh).address, cformat("qh_initqhull_globals: for %s | %s\n"), Ref(to=qh[].rbox_command[0]).address, Ref(to=qh[].qhull_command[0]).address)
    if numpoints < 1 or numpoints > qh_POINTSmax:
        fprintf(qh, 6412, ferr(qh).address, cformat("qhull input error (qh_initqhull_globals): expecting between 1 and %d points.  Got %d %d-d points\n"), Int32(qh_POINTSmax), Int32(numpoints), Int32(dim))
        errexit(qh, qh_ERRinput)
        # same error message in qh_readpoints
    qh[].POINTSmalloc = ismalloc
    qh[].first_point = points
    qh[].num_points = numpoints
    qh[].input_dim = dim
    qh[].hull_dim = dim
    if (not qh[].NOpremerge and not qh[].MERGEexact and not qh[].PREmerge
            and qh[].JOGGLEmax > REALmax / 2):
        qh[].MERGING = True
        if qh[].hull_dim <= 4:
            qh[].PREmerge = True
            option(qh, "_pre-merge")
        else:
            qh[].MERGEexact = True
            option(qh, "Qxact-merge")
    elif qh[].MERGEexact:
        qh[].MERGING = True
    if qh[].NOpremerge and (qh[].MERGEexact or qh[].PREmerge):
        fprintf(qh, 7095, ferr(qh).address, cformat("qhull option warning: 'Q0-no-premerge' ignored due to exact merge ('Qx') or pre-merge ('C-n' or 'A-n')\n"))
    if (qh[].TRIangulate and qh[].JOGGLEmax < REALmax / 2 and not qh[].PREmerge
            and not qh[].POSTmerge and qh[].PRINTprecision):
        fprintf(qh, 7038, ferr(qh).address, cformat("qhull option warning: joggle ('QJ') produces simplicial output (i.e., triangles in 2-D).  Unless merging is requested, option 'Qt' has no effect\n"))
    if (qh[].JOGGLEmax < REALmax / 2 and qh[].DELAUNAY and not qh[].SCALEinput
            and not qh[].SCALElast):
        qh[].SCALElast = True
        option(qh, "Qbbound-last-qj")
    if (qh[].MERGING and not qh[].POSTmerge and qh[].premerge_cos > REALmax / 2
            and qh[].premerge_centrum == 0.0):
        qh[].ZEROcentrum = True
        qh[].ZEROall_ok = True
        option(qh, "_zero-centrum")
    if qh[].JOGGLEmax < REALmax / 2 and REALepsilon > 2e-8 and qh[].PRINTprecision:
        fprintf(qh, 7039, ferr(qh).address, cformat("qhull warning: real epsilon, %2.2g, is probably too large for joggle('QJn')\nRecompile with double precision reals(see user_r.h).\n"), Float64(REALepsilon))
    if qh[].DELAUNAY and qh[].KEEPcoplanar and not qh[].KEEPinside:
        qh[].KEEPinside = True
        option(qh, "Qinterior-keep")
    if qh[].VORONOI and not qh[].DELAUNAY:
        fprintf(qh, 6038, ferr(qh).address, cformat("qhull internal error (qh_initqhull_globals): if qh.VORONOI is set, qh.DELAUNAY must be set.  Qhull constructs the Delaunay triangulation in order to compute the Voronoi diagram\n"))
        errexit(qh, qh_ERRqhull)
    if qh[].DELAUNAY and qh[].HALFspace:
        fprintf(qh, 6046, ferr(qh).address, cformat("qhull option error: can not use Delaunay('d') or Voronoi('v') with halfspace intersection('H')\n"))
        errexit(qh, qh_ERRinput)
        # same error message in qh_readpoints
    if not qh[].DELAUNAY and (qh[].UPPERdelaunay or qh[].ATinfinity):
        fprintf(qh, 6047, ferr(qh).address, cformat("qhull option error: use upper-Delaunay('Qu') or infinity-point('Qz') with Delaunay('d') or Voronoi('v')\n"))
        errexit(qh, qh_ERRinput)
    if qh[].UPPERdelaunay and qh[].ATinfinity:
        fprintf(qh, 6048, ferr(qh).address, cformat("qhull option error: can not use infinity-point('Qz') with upper-Delaunay('Qu')\n"))
        errexit(qh, qh_ERRinput)
    if qh[].MERGEpinched and qh[].ONLYgood:
        fprintf(qh, 6362, ferr(qh).address, cformat("qhull option error: can not use merge-pinched-vertices ('Q14') with good-facets-only ('Qg')\n"))
        errexit(qh, qh_ERRinput)
    if qh[].MERGEpinched and qh[].hull_dim == 2:
        if tracing(qh, 2):
            fprintf(qh, 2108, ferr(qh).address, cformat("qh_initqhull_globals: disable qh.MERGEpinched for 2-d.  It has no effect"))
        qh[].MERGEpinched = False
    if qh[].SCALElast and not qh[].DELAUNAY and qh[].PRINTprecision:
        fprintf(qh, 7040, ferr(qh).address, cformat("qhull option warning: option 'Qbb' (scale-last-coordinate) is normally used with 'd' or 'v'\n"))
    var docheckmax = not qh[].SKIPcheckmax and (qh[].MERGING or qh[].APPROXhull)
    qh[].DOcheckmax = docheckmax
    var keepnearinside = (docheckmax and not (qh[].KEEPinside and qh[].KEEPcoplanar)
                          and not qh[].NOnearinside)
    qh[].KEEPnearinside = keepnearinside
    if qh[].MERGING:
        qh[].CENTERtype = AScentrum
    elif qh[].VORONOI:
        qh[].CENTERtype = ASvoronoi
    if qh[].TESTvneighbors and not qh[].MERGING:
        fprintf(qh, 6049, ferr(qh).address, cformat("qhull option error: test vertex neighbors('Qv') needs a merge option\n"))
        errexit(qh, qh_ERRinput)
    if qh[].PROJECTinput or (qh[].DELAUNAY and qh[].PROJECTdelaunay):
        qh[].hull_dim = qh[].hull_dim - qh[].PROJECTinput
        if qh[].DELAUNAY:
            qh[].hull_dim = qh[].hull_dim + 1
            if qh[].ATinfinity:
                extra = 1
    if qh[].hull_dim <= 1:
        fprintf(qh, 6050, ferr(qh).address, cformat("qhull error: dimension %d must be > 1\n"), Int32(qh[].hull_dim))
        errexit(qh, qh_ERRinput)
    var factorial = 1.0
    var k: Int32 = 2
    while k < qh[].hull_dim:
        factorial *= Float64(k)
        k += 1
    qh[].AREAfactor = 1.0 / factorial
    if tracing(qh, 2):
        fprintf(qh, 2005, ferr(qh).address, cformat("qh_initqhull_globals: initialize globals.  input_dim %d, numpoints %d, malloc? %d, projected %d to hull_dim %d\n"), Int32(qh[].input_dim), Int32(numpoints), Int32(ismalloc), Int32(qh[].PROJECTinput), Int32(qh[].hull_dim))
    qh[].normal_size = qh[].hull_dim * 8
    qh[].center_size = qh[].normal_size - 8
    var pointsneeded = qh[].hull_dim + 1
    if qh[].hull_dim > qh_DIMmergeVertex:
        qh[].MERGEvertices = False
        option(qh, "Q3-no-merge-vertices-dim-high")
    if qh[].GOODpoint:
        pointsneeded += 1
    if qh[].RERUN > 1:
        qh[].TRACElastrun = qh[].IStracing  # qh_build_withrestart duplicates next conditional
        if qh[].IStracing and qh[].IStracing != -1:
            fprintf(qh, 8162, ferr(qh).address, cformat("qh_initqhull_globals: trace last of TR%d runs at level %d\n"), Int32(qh[].RERUN), Int32(qh[].IStracing))
            qh[].IStracing = 0
    elif (qh[].TRACEpoint != qh_IDnone or qh[].TRACEdist < REALmax / 2
            or qh[].TRACEmerge):
        qh[].TRACElevel = qh[].IStracing if qh[].IStracing else Int32(3)
        qh[].IStracing = 0
    if qh[].ROTATErandom == 0 or qh[].ROTATErandom == -1:
        var timedata = Int64(0)
        var seed = Int32(external_call["time", Int64](Pointer(to=timedata)))
        if qh[].ROTATErandom == -1:
            seed = -seed
            option(qh, "QRandom-seed", i=seed)
        else:
            option(qh, "QRotate-random", i=seed)
        qh[].ROTATErandom = seed
    var seed = qh[].ROTATErandom
    if seed == INT_MIN:  # default value
        seed = 1
    elif seed < 0:
        seed = -seed
    srand(qh, seed)
    var randr = 0.0
    for _ in range(1000):
        var randi = rand(qh)
        randr += Float64(randi)
        if Float64(randi) > RANDOM_MAX:
            fprintf(qh, 8036, ferr(qh).address, cformat("qhull configuration error (qh_RANDOMmax in user_r.h): random integer %d > qh_RANDOMmax (%.8g)\n"), Int32(randi), Float64(RANDOM_MAX))
            errexit(qh, qh_ERRinput)
    srand(qh, seed)
    randr = randr / 1000
    if randr < RANDOM_MAX * 0.1 or randr > RANDOM_MAX * 0.9:
        fprintf(qh, 8037, ferr(qh).address, cformat("qhull configuration warning (qh_RANDOMmax in user_r.h): average of 1000 random integers (%.2g) is much different than expected (%.2g).  Is qh_RANDOMmax (%.2g) wrong?\n"), Float64(randr), Float64(RANDOM_MAX * 0.5), Float64(RANDOM_MAX))
    qh[].RANDOMa = 2.0 * qh[].RANDOMfactor / RANDOM_MAX
    qh[].RANDOMb = 1.0 - qh[].RANDOMfactor
    if Float64(HASHfactor) < 1.1:
        fprintf(qh, 6052, ferr(qh).address, cformat("qhull internal error (qh_initqhull_globals): qh_HASHfactor %d must be at least 1.1.  Qhull uses linear hash probing\n"), Int32(HASHfactor))
        errexit(qh, qh_ERRqhull)
    if numpoints + extra < pointsneeded:
        fprintf(qh, 6214, ferr(qh).address, cformat("qhull input error: not enough points(%d) to construct initial simplex (need %d)\n"), Int32(numpoints), Int32(pointsneeded))
        errexit(qh, qh_ERRinput)
    initqhull_outputflags(qh)


def initqhull_mem(qh: Ref[QhT]) raises QhullFailure:
    """qh_initqhull_mem: initializes mem_r.c for qhull (the quick sizes depend on qh.hull_dim)."""
    var numsizes: Int32 = 8 + 10
    mem_initbuffers(qh, qh[].IStracing, MEMalign, numsizes, MEMbufsize, MEMinitbuf)
    mem_size(qh, VERTEXT_SIZE)
    if qh[].MERGING:
        mem_size(qh, RIDGET_SIZE)
        mem_size(qh, MERGET_SIZE)
    mem_size(qh, FACETT_SIZE)
    var i = SETT_SIZE + (qh[].hull_dim - 1) * SETelemsize  # ridge.vertices
    mem_size(qh, i)
    mem_size(qh, qh[].normal_size)  # normal
    i += SETelemsize  # facet.vertices, .ridges, .neighbors
    mem_size(qh, i)
    user_memsizes(qh)
    mem_setup(qh)


def initqhull_outputflags(qh: Ref[QhT]) raises QhullFailure:
    """qh_initqhull_outputflags: checks and adjusts the output flags."""
    var printgeom = False
    var printmath = False
    var printcoplanar = False
    if tracing(qh, 3):
        fprintf(qh, 3024, ferr(qh).address, cformat("qh_initqhull_outputflags: %s\n"), Ref(to=qh[].qhull_command[0]).address)
    if not (qh[].PRINTgood or qh[].PRINTneighbors):
        if (qh[].DELAUNAY or qh[].KEEParea or qh[].KEEPminArea < REALmax / 2
                or qh[].KEEPmerge
                or (not qh[].ONLYgood and (qh[].GOODvertex or qh[].GOODpoint))):
            qh[].PRINTgood = True
            option(qh, "Pgood")
    if qh[].PRINTtransparent:
        if (qh[].hull_dim != 4 or not qh[].DELAUNAY or qh[].VORONOI
                or qh[].DROPdim >= 0):
            fprintf(qh, 6215, ferr(qh).address, cformat("qhull option error: transparent Delaunay('Gt') needs 3-d Delaunay('d') w/o 'GDn'\n"))
            errexit(qh, qh_ERRinput)
        qh[].DROPdim = 3
        qh[].PRINTridges = True
    var i = qh_PRINTEND
    while i:
        i -= 1
        var format = qh[].PRINTout[Int(i)]
        if format == PRINTgeom:
            printgeom = True
        elif format == PRINTmathematica or format == PRINTmaple:
            printmath = True
        elif format == PRINTcoplanars:
            printcoplanar = True
        elif format == PRINTpointnearest:
            printcoplanar = True
        elif format == PRINTpointintersect and not qh[].HALFspace:
            fprintf(qh, 6053, ferr(qh).address, cformat("qhull option error: option 'Fp' is only used for \nhalfspace intersection('Hn,n,n').\n"))
            errexit(qh, qh_ERRinput)
        elif format == PRINTtriangles and (qh[].HALFspace or qh[].VORONOI):
            fprintf(qh, 6054, ferr(qh).address, cformat("qhull option error: option 'Ft' is not available for Voronoi vertices ('v') or halfspace intersection ('H')\n"))
            errexit(qh, qh_ERRinput)
        elif format == PRINTcentrums and qh[].VORONOI:
            fprintf(qh, 6055, ferr(qh).address, cformat("qhull option error: option 'FC' is not available for Voronoi vertices('v')\n"))
            errexit(qh, qh_ERRinput)
        elif format == PRINTvertices:
            if qh[].VORONOI:
                option(qh, "Fvoronoi")
            else:
                option(qh, "Fvertices")
    if printcoplanar and qh[].DELAUNAY and qh[].JOGGLEmax < REALmax / 2:
        if qh[].PRINTprecision:
            fprintf(qh, 7041, ferr(qh).address, cformat("qhull option warning: 'QJ' (joggle) will usually prevent coincident input sites for options 'Fc' and 'FP'\n"))
    if printmath and (qh[].hull_dim > 3 or qh[].VORONOI):
        fprintf(qh, 6056, ferr(qh).address, cformat("qhull option error: Mathematica and Maple output is only available for 2-d and 3-d convex hulls and 2-d Delaunay triangulations\n"))
        errexit(qh, qh_ERRinput)
    if printgeom:
        if qh[].hull_dim > 4:
            fprintf(qh, 6057, ferr(qh).address, cformat("qhull option error: Geomview output is only available for 2-d, 3-d and 4-d\n"))
            errexit(qh, qh_ERRinput)
        if qh[].PRINTnoplanes and not (qh[].PRINTcoplanar or qh[].PRINTcentrums
                or qh[].PRINTdots or qh[].PRINTspheres or qh[].DOintersections
                or qh[].PRINTridges):
            fprintf(qh, 6058, ferr(qh).address, cformat("qhull option error: no output specified for Geomview\n"))
            errexit(qh, qh_ERRinput)
        if qh[].VORONOI and (qh[].hull_dim > 3 or qh[].DROPdim >= 0):
            fprintf(qh, 6059, ferr(qh).address, cformat("qhull option error: Geomview output for Voronoi diagrams only for 2-d\n"))
            errexit(qh, qh_ERRinput)
        # can not warn about furthest-site Geomview output: no lower_threshold
        if (qh[].hull_dim == 4 and qh[].DROPdim == -1
                and (qh[].PRINTcoplanar or qh[].PRINTspheres or qh[].PRINTcentrums)):
            fprintf(qh, 7042, ferr(qh).address, cformat("qhull option warning: coplanars, vertices, and centrums output not available for 4-d output(ignored).  Could use 'GDn' instead.\n"))
            qh[].PRINTcentrums = False
            qh[].PRINTspheres = False
            qh[].PRINTcoplanar = False
    if not qh[].KEEPcoplanar and not qh[].KEEPinside and not qh[].ONLYgood:
        if (qh[].PRINTcoplanar and qh[].PRINTspheres) or printcoplanar:
            if qh[].QHULLfinished:
                fprintf(qh, 7072, ferr(qh).address, cformat("qhull output warning: ignoring coplanar points, option 'Qc' was not set for the first run of qhull.\n"))
            else:
                qh[].KEEPcoplanar = True
                option(qh, "Qcoplanar")
    qh[].PRINTdim = qh[].hull_dim
    if qh[].DROPdim >= 0:  # after Geomview checks
        if qh[].DROPdim < qh[].hull_dim:
            qh[].PRINTdim = qh[].PRINTdim - 1
            if not printgeom or qh[].hull_dim < 3:
                fprintf(qh, 7043, ferr(qh).address, cformat("qhull option warning: drop dimension 'GD%d' is only available for 3-d/4-d Geomview\n"), Int32(qh[].DROPdim))
        else:
            qh[].DROPdim = -1
    elif qh[].VORONOI:
        qh[].DROPdim = qh[].hull_dim - 1
        qh[].PRINTdim = qh[].hull_dim - 1


def initqhull_start(qh: Ref[QhT], infile: Ref[NoneType], outfile: Ref[NoneType], errfile: Ref[NoneType]) raises QhullFailure:
    """qh_initqhull_start: initializes the statistics, then qh_initqhull_start2."""
    initstatistics(qh)
    initqhull_start2(qh, infile, outfile, errfile)


def initqhull_start2(qh: Ref[QhT], infile: Ref[NoneType], outfile: Ref[NoneType], errfile: Ref[NoneType]) raises QhullFailure:
    """qh_initqhull_start2: clears qhT (except qh.qhmem and qh.qhstat) and sets the default values."""
    _ = external_call["clock", Int64]()  # qh_CPUclock: start the clock(for qh_clock).  One-shot.
    # memset is the same in qh_freeqhull() and qh_initqhull_start2()
    _ = external_call["memset", UInt64](qh, Int32(0), UInt64(QHT_CLEARsize))  # every field is 0, FALSE, NULL
    qh[].NOerrexit = True
    qh[].DROPdim = -1
    qh[].ferr = errfile
    qh[].fin = infile
    qh[].fout = outfile
    qh[].furthest_id = qh_IDunknown
    qh[].JOGGLEmax = REALmax
    qh[].KEEPminArea = REALmax
    qh[].last_low = REALmax
    qh[].last_high = REALmax
    qh[].last_newhigh = REALmax
    qh[].last_random = 1  # reentrant only
    qh[].lastcpu = 0.0
    qh[].max_outside = 0.0
    qh[].max_vertex = 0.0
    qh[].MAXabs_coord = 0.0
    qh[].MAXsumcoord = 0.0
    qh[].MAXwidth = -REALmax
    qh[].MERGEindependent = True
    qh[].MINdenom_1 = fmax_(1.0 / REALmax, REALmin)  # used by qh_scalepoints
    qh[].MINoutside = 0.0
    qh[].MINvisible = REALmax
    qh[].MAXcoplanar = REALmax
    qh[].outside_err = REALmax
    qh[].premerge_centrum = 0.0
    qh[].premerge_cos = REALmax
    qh[].PRINTprecision = True
    qh[].PRINTradius = 0.0
    qh[].postmerge_cos = REALmax
    qh[].postmerge_centrum = 0.0
    qh[].ROTATErandom = INT_MIN
    qh[].MERGEvertices = True
    qh[].totarea = 0.0
    qh[].totvol = 0.0
    qh[].TRACEdist = REALmax
    qh[].TRACEpoint = qh_IDnone  # recompile to trace a point, or use 'TPn'
    qh[].tracefacet_id = UINT_MAX  # recompile to trace a facet
    qh[].traceridge_id = UINT_MAX  # recompile to trace a ridge
    qh[].tracevertex_id = UINT_MAX  # recompile to trace a vertex
    var timedata = Int64(0)
    var seed = Int32(external_call["time", Int64](Pointer(to=timedata)))
    srand(qh, seed)
    qh[].run_id = rand(qh)
    if not qh[].run_id:
        qh[].run_id = qh[].run_id + 1  # guarantee non-zero
    option(qh, "run-id", i=qh[].run_id)
    _ = external_call["strcat", UInt64](Ref(to=qh[].qhull), cstr("qhull"))


def initthresholds(qh: Ref[QhT], command: Ref[UInt8]) raises QhullFailure:
    """qh_initthresholds: the thresholds for printing ('Pdn', 'PDn') and the bounds for scaling ('Qbk',
    'QBk', 'QbB') from command."""
    var s = command
    var lastwarning = Ref[UInt8]()
    var maxdim = qh[].input_dim
    if qh[].DELAUNAY and (qh[].PROJECTdelaunay or qh[].PROJECTinput):
        maxdim += 1
    while s[]:
        if s[] == c_("-"):
            s += 1
        if s[] == c_("P"):
            var lastoption = s
            s += 1
            while s[]:
                var key = s[]
                s += 1
                if isspace(key):
                    break
                if key == c_("d") or key == c_("D"):
                    if not isdigit(s[]):
                        fprintf(qh, 7044, ferr(qh).address, cformat("qhull option warning: no dimension given for Print option 'P%c' at: %s.  Ignored\n"), Int32(Int8(key)), (s - 1).address)
                        lastwarning = lastoption
                        continue
                    var idx = strtol_s(s)
                    if idx >= qh[].hull_dim:
                        fprintf(qh, 7045, ferr(qh).address, cformat("qhull option warning: dimension %d for Print option 'P%c' is >= %d.  Ignored\n"), Int32(idx), Int32(Int8(key)), Int32(qh[].hull_dim))
                        lastwarning = lastoption
                        continue
                    var value: Float64
                    if s[] == c_(":"):
                        s += 1
                        value = strtod_s(s)
                        if fabs_(value) > 1.0:
                            fprintf(qh, 7046, ferr(qh).address, cformat("qhull option warning: value %2.4g for Print option 'P%c' is > +1 or < -1.  Ignored\n"), Float64(value), Int32(Int8(key)))
                            lastwarning = lastoption
                            continue
                    else:
                        value = 0.0
                    if key == c_("d"):
                        qh[].lower_threshold[Int(idx)] = value
                    else:
                        qh[].upper_threshold[Int(idx)] = value
        elif s[] == c_("Q"):
            var lastoption = s
            s += 1
            while s[]:
                var key = s[]
                s += 1
                if isspace(key):
                    break
                if key == c_("b") and s[] == c_("B"):
                    s += 1
                    var k = maxdim
                    while k:
                        k -= 1
                        qh[].lower_bound[Int(k)] = -qh_DEFAULTbox
                        qh[].upper_bound[Int(k)] = qh_DEFAULTbox
                elif key == c_("b") and s[] == c_("b"):
                    s += 1
                elif key == c_("b") or key == c_("B"):
                    if not isdigit(s[]):
                        fprintf(qh, 7047, ferr(qh).address, cformat("qhull option warning: no dimension given for Qhull option 'Q%c'\n"), Int32(Int8(key)))
                        lastwarning = lastoption
                        continue
                    var idx = strtol_s(s)
                    if idx >= maxdim:
                        fprintf(qh, 7048, ferr(qh).address, cformat("qhull option warning: dimension %d for Qhull option 'Q%c' is >= %d.  Ignored\n"), Int32(idx), Int32(Int8(key)), Int32(maxdim))
                        lastwarning = lastoption
                        continue
                    var value: Float64
                    if s[] == c_(":"):
                        s += 1
                        value = strtod_s(s)
                    elif key == c_("b"):
                        value = -qh_DEFAULTbox
                    else:
                        value = qh_DEFAULTbox
                    if key == c_("b"):
                        qh[].lower_bound[Int(idx)] = value
                    else:
                        qh[].upper_bound[Int(idx)] = value
        else:
            while s[] and not isspace(s[]):
                s += 1
        while isspace(s[]):
            s += 1
    var k = qh[].hull_dim
    while k:
        k -= 1
        if qh[].lower_threshold[Int(k)] > -REALmax / 2:
            qh[].GOODthreshold = True
            if qh[].upper_threshold[Int(k)] < REALmax / 2:
                qh[].SPLITthresholds = True
                qh[].GOODthreshold = False
                break
        elif qh[].upper_threshold[Int(k)] < REALmax / 2:
            qh[].GOODthreshold = True
    if lastwarning and not qh[].ALLOWwarning:
        fprintf(qh, 6036, ferr(qh).address, cformat("qhull option error: see previous warnings, use 'Qw' to override: '%s' (last offset %d)\n"), command.address, Int32(truncate_offset(lastwarning.address - command.address)))
        errexit(qh, qh_ERRinput)


def lib_check(qhullLibraryType: Int32, qhTsize: Int32, vertexTsize: Int32, ridgeTsize: Int32, facetTsize: Int32,
              setTsize: Int32, qhmemTsize: Int32):
    """qh_lib_check: reports an error if the library does not agree with the caller (no qh_errexit)."""
    var last_errcode = qh_ERRnone
    if qhullLibraryType == QHULL_NON_REENTRANT:  # 0
        fprintf_stderr(6257, stderr_file().address, cformat("qh_lib_check: Incorrect qhull library called.  Caller uses non-reentrant Qhull with a static qhT.  Qhull library is reentrant.\n"))
        last_errcode = 6257
    elif qhullLibraryType == QHULL_QH_POINTER:  # 1
        fprintf_stderr(6258, stderr_file().address, cformat("qh_lib_check: Incorrect qhull library called.  Caller uses non-reentrant Qhull with a dynamic qhT via qh_QHpointer.  Qhull library is reentrant.\n"))
        last_errcode = 6258
    elif qhullLibraryType != QHULL_REENTRANT:  # 2
        fprintf_stderr(6262, stderr_file().address, cformat("qh_lib_check: Expecting qhullLibraryType QHULL_NON_REENTRANT(0), QHULL_QH_POINTER(1), or QHULL_REENTRANT(2).  Got %d\n"), Int32(qhullLibraryType))
        last_errcode = 6262
    if qhTsize != Int32(QH_SIZE):
        fprintf_stderr(6249, stderr_file().address, cformat("qh_lib_check: Incorrect qhull library called.  Size of qhT for caller is %d, but for qhull library is %d.\n"), Int32(qhTsize), Int32(QH_SIZE))
        last_errcode = 6249
    if vertexTsize != Int32(VERTEXT_SIZE):
        fprintf_stderr(6250, stderr_file().address, cformat("qh_lib_check: Incorrect qhull library called.  Size of vertexT for caller is %d, but for qhull library is %d.\n"), Int32(vertexTsize), Int32(VERTEXT_SIZE))
        last_errcode = 6250
    if ridgeTsize != Int32(RIDGET_SIZE):
        fprintf_stderr(6251, stderr_file().address, cformat("qh_lib_check: Incorrect qhull library called.  Size of ridgeT for caller is %d, but for qhull library is %d.\n"), Int32(ridgeTsize), Int32(RIDGET_SIZE))
        last_errcode = 6251
    if facetTsize != Int32(FACETT_SIZE):
        fprintf_stderr(6252, stderr_file().address, cformat("qh_lib_check: Incorrect qhull library called.  Size of facetT for caller is %d, but for qhull library is %d.\n"), Int32(facetTsize), Int32(FACETT_SIZE))
        last_errcode = 6252
    if setTsize and setTsize != Int32(SETT_SIZE):
        fprintf_stderr(6253, stderr_file().address, cformat("qh_lib_check: Incorrect qhull library called.  Size of setT for caller is %d, but for qhull library is %d.\n"), Int32(setTsize), Int32(SETT_SIZE))
        last_errcode = 6253
    if qhmemTsize and UInt64(Int(qhmemTsize)) != UInt64(QHMEM_SIZE):  # int compared with size_t
        fprintf_stderr(6254, stderr_file().address, cformat("qh_lib_check: Incorrect qhull library called.  Size of qhmemT for caller is %d, but for qhull library is %d.\n"), Int32(qhmemTsize), Int32(QHMEM_SIZE))
        last_errcode = 6254
    if last_errcode:
        fprintf_stderr(6259, stderr_file().address, cformat("qhull internal error (qh_lib_check): Cannot continue due to QH%d.  '%s' is not reentrant (e.g., qhull.so) or out-of-date.  Exit with %d\n"), Int32(last_errcode), cformat(VERSION2), Int32(last_errcode - 6200))
        qh_exit(last_errcode - 6200)  # can not use qh_errexit(), must be less than 255


def option(
    qh: Ref[QhT], opt: StaticString, i: Optional[Int32] = None, r: Optional[Float64] = None
) raises QhullFailure:
    option(qh, cstr(opt), i, r)


def option(
    qh: Ref[QhT], opt: Ref[UInt8], i: Optional[Int32] = None, r: Optional[Float64] = None
) raises QhullFailure:
    """qh_option: appends an option description to qh.qhull_options (no qh_errexit except for a long
    option)."""
    var buf = Array[UInt8, OPTIONbufsize](fill=0)
    var bufp = Ref(to=buf[0])
    if UInt64(Int(strlen(opt))) > UInt64(OPTIONbufsize - 30 - 30):
        fprintf(qh, 6408, ferr(qh).address, cformat("qhull internal error (qh_option): option (%d chars) has more than %d chars.  May overflow temporary buffer.  Option '%s'\n"), Int32(strlen(opt)), Int32(OPTIONbufsize - 30 - 30), opt.address)
        errexit(qh, qh_ERRqhull)
    var buflen: Int32 = 0
    buflen += external_call["snprintf", Int32, num_fixed_args=3](bufp.address, UInt64(OPTIONbufsize), cformat("  %s"), opt.address)
    if i:
        buflen += external_call["snprintf", Int32, num_fixed_args=3]((bufp + Int(buflen)).address,
                                                           UInt64(OPTIONbufsize) - UInt64(Int(buflen)), cformat(" %d"), i.value())
    if r:
        buflen += external_call["snprintf", Int32, num_fixed_args=3]((bufp + Int(buflen)).address,
                                                           UInt64(OPTIONbufsize) - UInt64(Int(buflen)), cformat(" %2.2g"), r.value())
    qh[].qhull_optionlen = qh[].qhull_optionlen + buflen
    var options = Ref(to=qh[].qhull_options[0])
    var remainder = Int32(Int64(UInt64(QHULL_OPTIONSsize) - UInt64(Int(strlen(options))))) - 1
    if remainder < 0:
        remainder = 0
    if qh[].qhull_optionlen >= qh_OPTIONline and remainder > 0:
        _ = external_call["strncat", UInt64](options, cstr("\n"), UInt64(Int(remainder)))
        remainder -= 1
        qh[].qhull_optionlen = buflen
    if buflen > remainder:
        if tracing(qh, 1):
            fprintf(qh, 1058, ferr(qh).address, cformat("qh_option: option would overflow qh.qhull_options. Truncated '%s'\n"), Ref(to=buf[0]).address)
    _ = external_call["strncat", UInt64](options, bufp, UInt64(UInt32(remainder)))


def zero(qh: Ref[QhT], errfile: Ref[NoneType]) raises QhullFailure:
    """qh_zero: clears all of qhT and initializes qh.qhmem for qh_new_qhull."""
    _ = external_call["memset", UInt64](qh, Int32(0), UInt64(QH_SIZE))  # every field is 0, FALSE, NULL
    qh[].NOerrexit = True
    mem_init(qh, errfile)

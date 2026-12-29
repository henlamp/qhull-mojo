# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Option parsing and qhT initialization and cleanup (global_r.c).

Local buffers cross call boundaries using typed pointers, not integer addresses.
"""
from cstdio import cptr, cformat, stderr_file, stdin_file, VERSION2
from qhull_errors import QhullFailure, NATIVE_CLEANUP_BOUNDARY
from std.collections import Array
from std.ffi import external_call
from raw import load, store
from qhull import cstr, errexit, f64, fprintf, fprintf_stderr, i32, ptr, qh_exit, qh_free, set_f64, \
    set_i32, set_ptr, set_u32, u32, flag, set_flag, out_ptr, out_at, out_addr, QHMEM_FERR, \
    QHMEM_LASTSIZE, MaybeReal, MaybeInt, maybe_at
from qhull_layout import *
from qhull_geom import fabs_, ferr, fmax_, qh_IDnone
from qhull_geom2 import REALmin, gram_schmidt, projectinput, rotateinput, scaleinput
from qhull_mem import mem_alloc, mem_free, mem_init, mem_initbuffers, mem_setup, mem_size
from qhull_poly import UINT_MAX, bool_u32, delfacet, delridge, delvertex, tracing
from qhull_random import RANDOM_MAX, argv_to_command, rand, randommatrix, srand, strlen, strtod, strtol
from qhull_set import SETT_SIZE, elem_addr, larger_quick, set_free, set_freelong, set_new, set_size, set_tempfree_all, \
    set_truncate
from qhull_stat import INT_MIN, initstatistics
from qhull_user import addr, user_memsizes
from qhull_io import copyfilename, skipfilename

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

comptime CharOut = Pointer[UInt8, MutAnyOrigin]


# --- helpers ---

@inline(.always)
def c_(text: StaticString) -> UInt8:
    """The one byte of an ASCII character."""
    return text.as_bytes()[0]


@inline(.always)
def ch(s: UInt64) -> UInt8:
    return load[UInt8](s)


@inline(.always)
def sch(s: UInt64) -> Int64:
    """(int)*s: char is signed."""
    return Int64(load[Int8](s))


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
def strtod_s(mut s: UInt64) -> Float64:
    """qh_strtod(s, &s)."""
    var endp = Array[UInt64, 1](fill=s)
    var value = strtod(s, out_ptr(endp))
    s = endp[0]
    return value


@inline(.always)
def strtod_t(s: UInt64, mut t: UInt64) -> Float64:
    """qh_strtod(s, &t)."""
    var endp = Array[UInt64, 1](fill=s)
    var value = strtod(s, out_ptr(endp))
    t = endp[0]
    return value


@inline(.always)
def strtol_s(mut s: UInt64) -> Int32:
    """qh_strtol(s, &s)."""
    var endp = Array[UInt64, 1](fill=s)
    var value = strtol(s, out_ptr(endp))
    s = endp[0]
    return value


@inline(.always)
def strtol_t(s: UInt64, mut t: UInt64) -> Int32:
    """qh_strtol(s, &t)."""
    var endp = Array[UInt64, 1](fill=s)
    var value = strtol(s, out_ptr(endp))
    t = endp[0]
    return value


@inline(.always)
def no_int() -> MaybeInt:
    return None


@inline(.always)
def no_real() -> MaybeReal:
    return None


@inline(.always)
def opt0(qh: UInt64, name: StaticString) raises QhullFailure:
    """qh_option(qh, name, NULL, NULL)."""
    option(qh, cstr(name), no_int(), no_real())


@inline(.always)
def opt_r(qh: UInt64, name: StaticString, offset: Int) raises QhullFailure:
    """qh_option(qh, name, NULL, &qh->field) for the realT field at offset."""
    option(qh, cstr(name), no_int(), maybe_at[Float64](qh + UInt64(offset)))


@inline(.always)
def opt_i(qh: UInt64, name: StaticString, offset: Int) raises QhullFailure:
    """qh_option(qh, name, &qh->field, NULL) for the int field at offset."""
    option(qh, cstr(name), maybe_at[Int32](qh + UInt64(offset)), no_real())


def opt_li(qh: UInt64, name: StaticString, value: Int32) raises QhullFailure:
    """qh_option(qh, name, &i, NULL) for a local i."""
    var cell = Array[Int32, 1](fill=value)
    option(qh, cstr(name), out_ptr(cell), no_real())


def opt_lr(qh: UInt64, name: StaticString, value: Float64) raises QhullFailure:
    """qh_option(qh, name, NULL, &r) for a local r."""
    var cell = Array[Float64, 1](fill=value)
    option(qh, cstr(name), no_int(), out_ptr(cell))


def opt_lir(qh: UInt64, name: StaticString, i: Int32, r: Float64) raises QhullFailure:
    """qh_option(qh, name, &i, &r) for locals i and r."""
    var icell = Array[Int32, 1](fill=i)
    var rcell = Array[Float64, 1](fill=r)
    option(qh, cstr(name), out_ptr(icell), out_ptr(rcell))


def option_buffer(qh: UInt64, text: CharOut) raises QhullFailure:
    """qh_option(qh, text, NULL, NULL) for a string in a local buffer of the caller."""
    option(qh, out_addr(text), no_int(), no_real())


def fprintf_buffer(qh: UInt64, fp: UInt64, msgcode: Int32, fmt: StaticString, text: CharOut) raises QhullFailure:
    """qh_fprintf(qh, fp, msgcode, fmt, text) for a string in a local buffer of the caller."""
    fprintf(qh, msgcode, cptr(fp), cformat(fmt), cptr(out_addr(text)))


@inline(.always)
def print_at(qh: UInt64, i: Int32) -> Int32:
    return i32(qh, QH_PRINTout + Int(i) * 4)


@inline(.always)
def real_at(array: UInt64, k: Int32) -> UInt64:
    return array + UInt64(Int(k) * 8)


# --- global_r.c ---

def appendprint(qh: UInt64, format: Int32):
    """qh_appendprint: appends format to qh.PRINTout unless already defined."""
    for i in range(Int(qh_PRINTEND)):
        var current = print_at(qh, Int32(i))
        if current == format and format != PRINTqhull:
            break
        if not current:
            set_i32(qh, QH_PRINTout + i * 4, format)
            break


def checkflags(qh: UInt64, command: UInt64, hiddenflags: UInt64) raises QhullFailure:
    """qh_checkflags: errors if command contains hiddenflags (space-delimited, starts and ends with a space)."""
    var s = command
    var t = UInt64(0)
    var chkkey = Array[UInt8, 4](fill=c_(" "))  # "   ": one character options ('s')
    var chkopt = Array[UInt8, 5](fill=c_(" "))  # "    ": two character options ('Ta')
    var chkopt2 = Array[UInt8, 6](fill=c_(" "))  # "     ": three character options ('Q12')
    chkkey[3] = 0
    chkopt[4] = 0
    chkopt2[5] = 0
    var waserr = False
    if ch(hiddenflags) != c_(" ") or ch(hiddenflags + UInt64(Int(strlen(hiddenflags)) - 1)) != c_(" "):
        fprintf(qh, 6026, cptr(ferr(qh)), cformat("qhull internal error (qh_checkflags): hiddenflags must start and end with a space: \"%s\"\n"), cptr(hiddenflags))
        errexit(qh, qh_ERRqhull)
    if external_call["strpbrk", UInt64](hiddenflags, cstr(",\n\r\t")):
        fprintf(qh, 6027, cptr(ferr(qh)), cformat("qhull internal error (qh_checkflags): hiddenflags contains commas, newlines, or tabs: \"%s\"\n"), cptr(hiddenflags))
        errexit(qh, qh_ERRqhull)
    while ch(s) and not isspace(ch(s)):  # skip program name
        s += 1
    while ch(s):
        while ch(s) and isspace(ch(s)):
            s += 1
        if ch(s) == c_("-"):
            s += 1
        if not ch(s):
            break
        var key = ch(s)
        s += 1
        var chkerr = 0  # NULL, else the length of the checked option string (4, 5 or 6 with the nul)
        if key == c_("T") and (ch(s) == c_("I") or ch(s) == c_("O")):  # TI or TO 'file name'
            s += 1
            s = skipfilename(qh, s)
            continue
        chkkey[1] = key
        if external_call["strstr", UInt64](hiddenflags, UInt64(Int(chkkey.unsafe_ptr()))):
            chkerr = 4
        elif isupper(key):
            var opt: UInt8
            var prevopt = c_(" ")
            chkopt[1] = key
            chkopt2[1] = key
            while not chkerr and ch(s) and not isspace(ch(s)):
                opt = ch(s)
                s += 1
                if isalpha(opt):
                    chkopt[2] = opt
                    if external_call["strstr", UInt64](hiddenflags, UInt64(Int(chkopt.unsafe_ptr()))):
                        chkerr = 5
                    if prevopt != c_(" "):
                        chkopt2[2] = prevopt
                        chkopt2[3] = opt
                        if external_call["strstr", UInt64](hiddenflags, UInt64(Int(chkopt2.unsafe_ptr()))):
                            chkerr = 6
                elif (key == c_("Q") and isdigit(opt) and prevopt != c_("b")
                        and (prevopt == c_(" ") or islower(prevopt))):
                    if isdigit(ch(s)):  # Q12
                        chkopt2[2] = opt
                        chkopt2[3] = ch(s)
                        s += 1
                        if external_call["strstr", UInt64](hiddenflags, UInt64(Int(chkopt2.unsafe_ptr()))):
                            chkerr = 6
                    else:
                        chkopt[2] = opt
                        if external_call["strstr", UInt64](hiddenflags, UInt64(Int(chkopt.unsafe_ptr()))):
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
                fprintf_option_error(qh, out_ptr(chkkey))
            elif chkerr == 5:
                chkopt[0] = c_("'")
                chkopt[3] = c_("'")
                fprintf_option_error(qh, out_ptr(chkopt))
            else:
                chkopt2[0] = c_("'")
                chkopt2[4] = c_("'")
                fprintf_option_error(qh, out_ptr(chkopt2))
            waserr = True
    if waserr:
        errexit(qh, qh_ERRinput)


def fprintf_option_error(qh: UInt64, chkerr: CharOut) raises QhullFailure:
    """Message 6029 of qh_checkflags."""
    fprintf_buffer(qh, ferr(qh), 6029, "qhull option error: option %s is not used with this program.\n             It may be used with qhull.\n",
                   chkerr)


def clear_outputflags(qh: UInt64):
    """qh_clear_outputflags: clears the output flags for QhullPoints."""
    set_u32(qh, QH_ANNOTATEoutput, 0)
    set_u32(qh, QH_DOintersections, 0)
    set_i32(qh, QH_DROPdim, -1)
    set_u32(qh, QH_FORCEoutput, 0)
    set_u32(qh, QH_GETarea, 0)
    set_i32(qh, QH_GOODpoint, 0)
    set_ptr(qh, QH_GOODpointp, 0)
    set_u32(qh, QH_GOODthreshold, 0)
    set_i32(qh, QH_GOODvertex, 0)
    set_ptr(qh, QH_GOODvertexp, 0)
    set_i32(qh, QH_IStracing, 0)
    set_i32(qh, QH_KEEParea, 0)
    set_i32(qh, QH_KEEPmerge, 0)
    set_f64(qh, QH_KEEPminArea, REALmax)
    set_u32(qh, QH_PRINTcentrums, 0)
    set_u32(qh, QH_PRINTcoplanar, 0)
    set_u32(qh, QH_PRINTdots, 0)
    set_u32(qh, QH_PRINTgood, 0)
    set_u32(qh, QH_PRINTinner, 0)
    set_u32(qh, QH_PRINTneighbors, 0)
    set_u32(qh, QH_PRINTnoplanes, 0)
    set_u32(qh, QH_PRINToptions1st, 0)
    set_u32(qh, QH_PRINTouter, 0)
    set_u32(qh, QH_PRINTprecision, 1)
    set_u32(qh, QH_PRINTridges, 0)
    set_u32(qh, QH_PRINTspheres, 0)
    set_u32(qh, QH_PRINTstatistics, 0)
    set_u32(qh, QH_PRINTsummary, 0)
    set_u32(qh, QH_PRINTtransparent, 0)
    set_u32(qh, QH_SPLITthresholds, 0)
    set_i32(qh, QH_TRACElevel, 0)
    set_u32(qh, QH_TRInormals, 0)
    set_u32(qh, QH_USEstdout, 0)
    set_u32(qh, QH_VERIFYoutput, 0)
    var k = i32(qh, QH_input_dim) + 1
    while k:  # duplicated in qh_initqhull_buffers and qh_clear_outputflags
        k -= 1
        store[Float64](real_at(ptr(qh, QH_lower_threshold), k), -REALmax)
        store[Float64](real_at(ptr(qh, QH_upper_threshold), k), REALmax)
        store[Float64](real_at(ptr(qh, QH_lower_bound), k), -REALmax)
        store[Float64](real_at(ptr(qh, QH_upper_bound), k), REALmax)
    for i in range(Int(qh_PRINTEND)):
        set_i32(qh, QH_PRINTout + i * 4, PRINTnone)
    if not i32(qh, QH_qhull_commandsiz2):
        set_i32(qh, QH_qhull_commandsiz2, strlen(qh + UInt64(QH_qhull_command)))
    else:
        store[UInt8](qh + UInt64(QH_qhull_command + Int(i32(qh, QH_qhull_commandsiz2))), 0)
    if not i32(qh, QH_qhull_optionsiz2):
        set_i32(qh, QH_qhull_optionsiz2, strlen(qh + UInt64(QH_qhull_options)))
    else:
        store[UInt8](qh + UInt64(QH_qhull_options + Int(i32(qh, QH_qhull_optionsiz2))), 0)
        set_i32(qh, QH_qhull_optionlen, qh_OPTIONline)  # start a new line


def clock(qh: UInt64) raises QhullFailure -> UInt64:
    """qh_clock: only defined for qh_CLOCKtype 2 (qh_CLOCKtype is 1)."""
    fprintf(qh, 6032, cptr(ferr(qh)), cformat("qhull internal error (qh_clock): use qh_CLOCKtype 2 in user_r.h\n"))
    errexit(qh, qh_ERRqhull)  # never returns
    return 0


def freebuffers(qh: UInt64) raises QhullFailure:
    """qh_freebuffers: frees the global memory buffers (must match qh_initqhull_buffers)."""
    if tracing(qh, 5):
        fprintf(qh, 5001, cptr(ferr(qh)), cformat("qh_freebuffers: freeing up global memory buffers\n"))
    # allocated by qh_initqhull_buffers
    set_free(qh, out_at[UInt64](qh + UInt64(QH_other_points)))
    set_free(qh, out_at[UInt64](qh + UInt64(QH_del_vertices)))
    set_free(qh, out_at[UInt64](qh + UInt64(QH_coplanarfacetset)))
    var hull_dim = i32(qh, QH_hull_dim)
    var input_dim = i32(qh, QH_input_dim)
    mem_free(qh, ptr(qh, QH_NEARzero), hull_dim * 8)
    mem_free(qh, ptr(qh, QH_lower_threshold), (input_dim + 1) * 8)
    mem_free(qh, ptr(qh, QH_upper_threshold), (input_dim + 1) * 8)
    mem_free(qh, ptr(qh, QH_lower_bound), (input_dim + 1) * 8)
    mem_free(qh, ptr(qh, QH_upper_bound), (input_dim + 1) * 8)
    mem_free(qh, ptr(qh, QH_gm_matrix), (hull_dim + 1) * hull_dim * 8)
    mem_free(qh, ptr(qh, QH_gm_row), (hull_dim + 1) * 8)
    set_ptr(qh, QH_upper_threshold, 0)
    set_ptr(qh, QH_lower_threshold, 0)
    set_ptr(qh, QH_NEARzero, 0)
    set_ptr(qh, QH_upper_bound, 0)
    set_ptr(qh, QH_lower_bound, 0)
    set_ptr(qh, QH_gm_matrix, 0)
    set_ptr(qh, QH_gm_row, 0)
    if ptr(qh, QH_line):  # allocated by qh_readinput, freed if no error
        qh_free(ptr(qh, QH_line))
    if ptr(qh, QH_half_space):
        qh_free(ptr(qh, QH_half_space))
    if ptr(qh, QH_temp_malloc):
        qh_free(ptr(qh, QH_temp_malloc))
    if ptr(qh, QH_feasible_point):  # allocated by qh_readfeasible
        qh_free(ptr(qh, QH_feasible_point))
    if ptr(qh, QH_feasible_string):  # allocated by qh_initflags
        qh_free(ptr(qh, QH_feasible_string))
    set_ptr(qh, QH_feasible_string, 0)
    set_ptr(qh, QH_line, 0)
    set_ptr(qh, QH_temp_malloc, 0)
    set_ptr(qh, QH_feasible_point, 0)
    set_ptr(qh, QH_half_space, 0)
    # usually allocated by qh_readinput
    if ptr(qh, QH_first_point) and u32(qh, QH_POINTSmalloc):
        qh_free(ptr(qh, QH_first_point))
        set_ptr(qh, QH_first_point, 0)
    if ptr(qh, QH_input_points) and u32(qh, QH_input_malloc):  # set by qh_joggleinput
        qh_free(ptr(qh, QH_input_points))
        set_ptr(qh, QH_input_points, 0)
    if tracing(qh, 5):
        fprintf(qh, 5002, cptr(ferr(qh)), cformat("qh_freebuffers: finished\n"))


def free_merges(qh: UInt64, offset: Int) raises QhullFailure:
    """FOREACHmerge_(qh->set at offset) qh_memfree(qh, merge, sizeof(mergeT))."""
    var set = ptr(qh, offset)
    if not set:
        return
    var mergep = elem_addr(set, 0)
    while True:
        var merge = load[UInt64](mergep)
        mergep += 8
        if not merge:
            break
        mem_free(qh, merge, MERGET_SIZE)


def freebuild(qh: UInt64, allmem: UInt32) raises QhullFailure:
    """qh_freebuild: frees the global memory of qh_initbuild and qh_buildhull (if !allmem, not the short
    memory)."""
    # free qhT global sets first, includes references from qh_buildhull
    if tracing(qh, 5):
        fprintf(qh, 5004, cptr(ferr(qh)), cformat("qh_freebuild: free global sets\n"))
    free_merges(qh, QH_facet_mergeset)  # usually empty
    free_merges(qh, QH_degen_mergeset)  # usually empty
    free_merges(qh, QH_vertex_mergeset)  # usually empty
    set_ptr(qh, QH_facet_mergeset, 0)  # temp set freed by qh_settempfree_all
    set_ptr(qh, QH_degen_mergeset, 0)  # temp set freed by qh_settempfree_all
    set_ptr(qh, QH_vertex_mergeset, 0)  # temp set freed by qh_settempfree_all
    set_free(qh, out_at[UInt64](qh + UInt64(QH_hash_table)))
    if tracing(qh, 5):
        fprintf(qh, 5003, cptr(ferr(qh)), cformat("qh_freebuild: free temporary sets (qh_settempfree_all)\n"))
    set_tempfree_all(qh)
    if tracing(qh, 1):
        fprintf(qh, 1005, cptr(ferr(qh)), cformat("qh_freebuild: free memory from qh_inithull and qh_buildhull\n"))
    if ptr(qh, QH_del_vertices):
        set_truncate(qh, ptr(qh, QH_del_vertices), 0)
    if allmem:
        while True:
            var vertex = ptr(qh, QH_vertex_list)
            if not vertex:
                break
            if ptr(vertex, VERTEX_next):
                delvertex(qh, vertex)
            else:
                mem_free(qh, vertex, VERTEXT_SIZE)  # sentinel
                set_ptr(qh, QH_vertex_list, 0)
                set_ptr(qh, QH_newvertex_list, 0)
                break
    elif u32(qh, QH_VERTEXneighbors):
        var vertex = ptr(qh, QH_vertex_list)
        while vertex and ptr(vertex, VERTEX_next):
            set_freelong(qh, out_at[UInt64](vertex + UInt64(VERTEX_neighbors)))
            vertex = ptr(vertex, VERTEX_next)
    set_u32(qh, QH_VERTEXneighbors, 0)
    set_ptr(qh, QH_GOODclosest, 0)
    if allmem:
        var facet = ptr(qh, QH_facet_list)
        while facet and ptr(facet, FACET_next):
            var ridges = ptr(facet, FACET_ridges)
            if ridges:
                var ridgep = elem_addr(ridges, 0)
                while True:
                    var ridge = load[UInt64](ridgep)
                    ridgep += 8
                    if not ridge:
                        break
                    set_flag(ridge, RIDGE_seen_BIT, False)
            facet = ptr(facet, FACET_next)
        while True:
            facet = ptr(qh, QH_facet_list)
            if not facet:
                break
            if (not flag(facet, FACET_newfacet_BIT) or not u32(qh, QH_NEWtentative)
                    or set_size(qh, ptr(facet, FACET_ridges)) > 1):  # skip tentative horizon ridges
                if tracing(qh, 4):
                    fprintf(qh, 4095, cptr(ferr(qh)), cformat("qh_freebuild: delete the previously-seen ridges of f%d\n"), Int32(u32(facet, FACET_id)))
                var ridges = ptr(facet, FACET_ridges)
                if ridges:
                    var ridgep = elem_addr(ridges, 0)
                    while True:
                        var ridge = load[UInt64](ridgep)
                        ridgep += 8
                        if not ridge:
                            break
                        if flag(ridge, RIDGE_seen_BIT):
                            delridge(qh, ridge)
                        else:
                            set_flag(ridge, RIDGE_seen_BIT, True)
            set_free(qh, out_at[UInt64](facet + UInt64(FACET_outsideset)))
            set_free(qh, out_at[UInt64](facet + UInt64(FACET_coplanarset)))
            set_free(qh, out_at[UInt64](facet + UInt64(FACET_neighbors)))
            set_free(qh, out_at[UInt64](facet + UInt64(FACET_ridges)))
            set_free(qh, out_at[UInt64](facet + UInt64(FACET_vertices)))
            if ptr(facet, FACET_next):
                delfacet(qh, facet)
            else:
                mem_free(qh, facet, FACETT_SIZE)
                set_ptr(qh, QH_facet_list, 0)
                set_ptr(qh, QH_newfacet_list, 0)
                set_ptr(qh, QH_visible_list, 0)
    else:
        var freeall = True
        if larger_quick(qh, i32(qh, QH_hull_dim) + 1)[0]:
            freeall = False
        var facet = ptr(qh, QH_facet_list)
        while facet and ptr(facet, FACET_next):
            set_freelong(qh, out_at[UInt64](facet + UInt64(FACET_outsideset)))
            set_freelong(qh, out_at[UInt64](facet + UInt64(FACET_coplanarset)))
            if not flag(facet, FACET_simplicial_BIT) or freeall:
                set_freelong(qh, out_at[UInt64](facet + UInt64(FACET_neighbors)))
                set_freelong(qh, out_at[UInt64](facet + UInt64(FACET_ridges)))
                set_freelong(qh, out_at[UInt64](facet + UInt64(FACET_vertices)))
            facet = ptr(facet, FACET_next)
    # qh internal constants
    mem_free(qh, ptr(qh, QH_interior_point), i32(qh, QH_normal_size))
    set_ptr(qh, QH_interior_point, 0)


def freeqhull_impl[recoverable: Bool](qh: UInt64, allmem: UInt32) raises QhullFailure:
    set_u32(qh, QH_NOerrexit, NATIVE_CLEANUP_BOUNDARY if recoverable else 1)
    if tracing(qh, 1):
        fprintf(qh, 1006, cptr(ferr(qh)), cformat("qh_freeqhull: free global memory\n"))
    freebuild(qh, allmem)
    freebuffers(qh)
    if tracing(qh, 1):
        fprintf(qh, 1061, cptr(ferr(qh)), cformat("qh_freeqhull: clear qhT except for qh.qhmem and qh.qhstat\n"))
    # memset is the same in qh_freeqhull() and qh_initqhull_start2()
    _ = external_call["memset", UInt64](qh, Int32(0), UInt64(QHT_CLEARsize))
    set_u32(qh, QH_NOerrexit, 1)


def freeqhull(qh: UInt64, allmem: UInt32) raises QhullFailure:
    """Preserve upstream C cleanup and error-boundary semantics."""
    freeqhull_impl[False](qh, allmem)


def freeqhull_native(qh: UInt64, allmem: UInt32) raises QhullFailure:
    freeqhull_impl[True](qh, allmem)


def init_A(qh: UInt64, infile: UInt64, outfile: UInt64, errfile: UInt64, argc: Int32, argv: UInt64) raises QhullFailure:
    """qh_init_A: initializes memory and stdio files and qh.qhull_command from argc/argv."""
    mem_init(qh, errfile)
    initqhull_start(qh, infile, outfile, errfile)
    init_qhull_command(qh, argc, argv)


def init_B(qh: UInt64, points: UInt64, numpoints: Int32, dim: Int32, ismalloc: UInt32) raises QhullFailure:
    """qh_init_B: initializes the globals for the points and projects, scales and rotates the input."""
    initqhull_globals(qh, points, numpoints, dim, ismalloc)
    if i32(qh, QHMEM_LASTSIZE) == 0:
        initqhull_mem(qh)
    # mem_r.c and qset_r.c are initialized
    initqhull_buffers(qh)
    initthresholds(qh, qh + UInt64(QH_qhull_command))
    if i32(qh, QH_PROJECTinput) or (u32(qh, QH_DELAUNAY) and u32(qh, QH_PROJECTdelaunay)):
        projectinput(qh)
    if u32(qh, QH_SCALEinput):
        scaleinput(qh)
    if i32(qh, QH_ROTATErandom) >= 0:
        randommatrix(qh, ptr(qh, QH_gm_matrix), i32(qh, QH_hull_dim), ptr(qh, QH_gm_row))
        if u32(qh, QH_DELAUNAY):
            var lastk = i32(qh, QH_hull_dim) - 1
            var gm_row = ptr(qh, QH_gm_row)
            for k in range(Int(lastk)):
                store[Float64](real_at(load[UInt64](gm_row + UInt64(k * 8)), lastk), 0.0)
                store[Float64](real_at(load[UInt64](gm_row + UInt64(Int(lastk) * 8)), Int32(k)), 0.0)
            store[Float64](real_at(load[UInt64](gm_row + UInt64(Int(lastk) * 8)), lastk), 1.0)
        _ = gram_schmidt(qh, i32(qh, QH_hull_dim), ptr(qh, QH_gm_row))
        rotateinput(qh, ptr(qh, QH_gm_row))


def init_qhull_command(qh: UInt64, argc: Int32, argv: UInt64) raises QhullFailure:
    """qh_init_qhull_command: qh.qhull_command from argc/argv (qh_exit if it is too short)."""
    if not argv_to_command(argc, argv, qh + UInt64(QH_qhull_command), Int32(QHULL_COMMANDsize)):
        # Assumes qh.ferr is defined.
        fprintf(qh, 6033, cptr(ferr(qh)), cformat("qhull input error: more than %d characters in command line.\n"), Int32(QHULL_COMMANDsize))
        qh_exit(qh_ERRinput)  # error reported, can not use qh_errexit


def initflags(qh: UInt64, command: UInt64) raises QhullFailure:
    """qh_initflags: sets the flags and constants of the options in command (ignores the first word)."""
    var s = command
    var t = command + UInt64(Int(strlen(command)))  # C leaves t undefined until a qh_strtod/qh_strtol sets it
    var lastwarning = UInt64(0)
    var isgeom = False
    if u32(qh, QH_NOerrexit):
        fprintf(qh, 6245, cptr(ferr(qh)), cformat("qhull internal error (qh_initflags): qh.NOerrexit was not cleared before calling qh_initflags().  It should be cleared after setjmp().  Exit qhull.\n"))
        qh_exit(qh_ERRqhull)
    var qhull_command = qh + UInt64(QH_qhull_command)
    if command <= qhull_command or command > qhull_command + UInt64(QHULL_COMMANDsize):
        if command != qhull_command:
            store[UInt8](qhull_command, 0)
            _ = external_call["strncat", UInt64](qhull_command, command,
                                                 UInt64(QHULL_COMMANDsize) - UInt64(Int(strlen(qhull_command))) - 1)
        while ch(s) and not isspace(ch(s)):  # skip program name
            s += 1
    while ch(s):
        while ch(s) and isspace(ch(s)):
            s += 1
        if ch(s) == c_("-"):
            s += 1
        if not ch(s):
            break
        var prev_s = s
        var key = ch(s)
        s += 1
        if key == c_("d"):
            opt0(qh, "delaunay")
            set_u32(qh, QH_DELAUNAY, 1)
        elif key == c_("f"):
            opt0(qh, "facets")
            appendprint(qh, PRINTfacets)
        elif key == c_("i"):
            opt0(qh, "incidence")
            appendprint(qh, PRINTincidences)
        elif key == c_("m"):
            opt0(qh, "mathematica")
            appendprint(qh, PRINTmathematica)
        elif key == c_("n"):
            opt0(qh, "normals")
            appendprint(qh, PRINTnormals)
        elif key == c_("o"):
            opt0(qh, "offFile")
            appendprint(qh, PRINToff)
        elif key == c_("p"):
            opt0(qh, "points")
            appendprint(qh, PRINTpoints)
        elif key == c_("s"):
            opt0(qh, "summary")
            set_u32(qh, QH_PRINTsummary, 1)
        elif key == c_("v"):
            opt0(qh, "voronoi")
            set_u32(qh, QH_VORONOI, 1)
            set_u32(qh, QH_DELAUNAY, 1)
        elif key == c_("A"):
            if not isdigit(ch(s)) and ch(s) != c_(".") and ch(s) != c_("-"):
                fprintf(qh, 7002, cptr(ferr(qh)), cformat("qhull input warning: no maximum cosine angle given for option 'An'.  A1.0 is coplanar\n"))
                lastwarning = s - 1
            else:
                if ch(s) == c_("-"):
                    set_f64(qh, QH_premerge_cos, -strtod_s(s))
                    opt_r(qh, "Angle-premerge-", QH_premerge_cos)
                    set_u32(qh, QH_PREmerge, 1)
                else:
                    set_f64(qh, QH_postmerge_cos, strtod_s(s))
                    opt_r(qh, "Angle-postmerge", QH_postmerge_cos)
                    set_u32(qh, QH_POSTmerge, 1)
                set_u32(qh, QH_MERGING, 1)
        elif key == c_("C"):
            if not isdigit(ch(s)) and ch(s) != c_(".") and ch(s) != c_("-"):
                fprintf(qh, 7003, cptr(ferr(qh)), cformat("qhull input warning: no centrum radius given for option 'Cn'\n"))
                lastwarning = s - 1
            else:
                if ch(s) == c_("-"):
                    set_f64(qh, QH_premerge_centrum, -strtod_s(s))
                    opt_r(qh, "Centrum-premerge-", QH_premerge_centrum)
                    set_u32(qh, QH_PREmerge, 1)
                else:
                    set_f64(qh, QH_postmerge_centrum, strtod_s(s))
                    opt_r(qh, "Centrum-postmerge", QH_postmerge_centrum)
                    set_u32(qh, QH_POSTmerge, 1)
                set_u32(qh, QH_MERGING, 1)
        elif key == c_("E"):
            if ch(s) == c_("-"):
                fprintf(qh, 6363, cptr(ferr(qh)), cformat("qhull option error: expecting a positive number for maximum roundoff 'En'.  Got '%s'\n"), cptr(s - 1))
                errexit(qh, qh_ERRinput)
            elif not isdigit(ch(s)):
                fprintf(qh, 7005, cptr(ferr(qh)), cformat("qhull option warning: no maximum roundoff given for option 'En'\n"))
                lastwarning = s - 1
            else:
                set_f64(qh, QH_DISTround, strtod_s(s))
                opt_r(qh, "Distance-roundoff", QH_DISTround)
                set_u32(qh, QH_SETroundoff, 1)
        elif key == c_("H"):
            var start = s
            set_u32(qh, QH_HALFspace, 1)
            _ = strtod_t(s, t)
            while t > s:
                if ch(t) and not isspace(ch(t)):
                    if ch(t) == c_(","):
                        t += 1
                    else:
                        fprintf(qh, 6364, cptr(ferr(qh)), cformat("qhull option error: expecting 'Hn,n,n,...' for feasible point of halfspace intersection. Got '%s'\n"), cptr(start - 1))
                        errexit(qh, qh_ERRinput)
                s = t
                _ = strtod_t(s, t)
            if start < t:
                var feasible = external_call["calloc", UInt64](t - start + 1, UInt64(1))
                set_ptr(qh, QH_feasible_string, feasible)
                if not feasible:
                    fprintf(qh, 6034, cptr(ferr(qh)), cformat("qhull error: insufficient memory for 'Hn,n,n'\n"))
                    errexit(qh, qh_ERRmem)
                _ = external_call["strncpy", UInt64](feasible, start, t - start)
                opt0(qh, "Halfspace-about")
                option(qh, ptr(qh, QH_feasible_string), no_int(), no_real())
            else:
                opt0(qh, "Halfspace")
        elif key == c_("R"):
            if not isdigit(ch(s)):
                fprintf(qh, 7007, cptr(ferr(qh)), cformat("qhull option warning: missing random perturbation for option 'Rn'\n"))
                lastwarning = s - 1
            else:
                set_f64(qh, QH_RANDOMfactor, strtod_s(s))
                opt_r(qh, "Random-perturb", QH_RANDOMfactor)
                set_u32(qh, QH_RANDOMdist, 1)
        elif key == c_("V"):
            if not isdigit(ch(s)) and ch(s) != c_("-"):
                fprintf(qh, 7008, cptr(ferr(qh)), cformat("qhull option warning: missing visible distance for option 'Vn'\n"))
                lastwarning = s - 1
            else:
                set_f64(qh, QH_MINvisible, strtod_s(s))
                opt_r(qh, "Visible", QH_MINvisible)
        elif key == c_("U"):
            if not isdigit(ch(s)) and ch(s) != c_("-"):
                fprintf(qh, 7009, cptr(ferr(qh)), cformat("qhull option warning: missing coplanar distance for option 'Un'\n"))
                lastwarning = s - 1
            else:
                set_f64(qh, QH_MAXcoplanar, strtod_s(s))
                opt_r(qh, "U-coplanar", QH_MAXcoplanar)
        elif key == c_("W"):
            if ch(s) == c_("-"):
                fprintf(qh, 6365, cptr(ferr(qh)), cformat("qhull option error: expecting a positive number for outside width 'Wn'.  Got '%s'\n"), cptr(s - 1))
                errexit(qh, qh_ERRinput)
            elif not isdigit(ch(s)):
                fprintf(qh, 7011, cptr(ferr(qh)), cformat("qhull option warning: missing outside width for option 'Wn'\n"))
                lastwarning = s - 1
            else:
                set_f64(qh, QH_MINoutside, strtod_s(s))
                opt_r(qh, "W-outside", QH_MINoutside)
                set_u32(qh, QH_APPROXhull, 1)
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
            fprintf(qh, 7094, cptr(ferr(qh)), cformat("qhull option warning: unknown option '%c'(%x)\n"), Int32(sch(s - 1)), UInt32(sch(s - 1)))
            lastwarning = s - 2
        if s - 1 == prev_s and ch(s) and not isspace(ch(s)):
            fprintf(qh, 7036, cptr(ferr(qh)), cformat("qhull option warning: missing space after option '%c'(%x), reserved for sub-options, ignoring '%c' options to next space\n"), Int32(sch(prev_s)), UInt32(sch(prev_s)), Int32(sch(prev_s)))
            lastwarning = s - 1
            while ch(s) and not isspace(ch(s)):
                s += 1
    if i32(qh, QH_STOPcone) and f64(qh, QH_JOGGLEmax) < REALmax / 2:
        fprintf(qh, 7078, cptr(ferr(qh)), cformat("qhull option warning: 'TCn' (stopCone) ignored when used with 'QJn' (joggle)\n"))
        lastwarning = command
    if isgeom and not u32(qh, QH_FORCEoutput) and print_at(qh, 1):
        fprintf(qh, 7037, cptr(ferr(qh)), cformat("qhull option warning: additional output formats ('Fc',etc.) are not compatible with Geomview ('G').  Use option 'Po' to override\n"))
        lastwarning = command
    if lastwarning and not u32(qh, QH_ALLOWwarning):
        fprintf(qh, 6035, cptr(ferr(qh)), cformat("qhull option error: see previous warnings, use 'Qw' to override: '%s' (last offset %d)\n"), cptr(command), Int32(truncate_offset(lastwarning - command)))
        errexit(qh, qh_ERRinput)
    if tracing(qh, 4):
        fprintf(qh, 4093, cptr(ferr(qh)), cformat("qh_initflags: option flags initialized\n"))
    # set derived values in qh_initqhull_globals


@inline(.always)
def truncate_offset(offset: UInt64) -> Int32:
    return Int32(Int64(offset))


def skip_option(qh: UInt64, mut s: UInt64):
    """while (*++s && !isspace(*s)): skip to the next space after an unknown sub-option."""
    s += 1
    while ch(s) and not isspace(ch(s)):
        s += 1


def initflags_F(qh: UInt64, mut s: UInt64, mut lastwarning: UInt64) raises QhullFailure:
    """The 'F' output options of qh_initflags."""
    while ch(s) and not isspace(ch(s)):
        var key = ch(s)
        s += 1
        if key == c_("a"):
            opt0(qh, "Farea")
            appendprint(qh, PRINTarea)
            set_u32(qh, QH_GETarea, 1)
        elif key == c_("A"):
            opt0(qh, "FArea-total")
            set_u32(qh, QH_GETarea, 1)
        elif key == c_("c"):
            opt0(qh, "Fcoplanars")
            appendprint(qh, PRINTcoplanars)
        elif key == c_("C"):
            opt0(qh, "FCentrums")
            appendprint(qh, PRINTcentrums)
        elif key == c_("d"):
            opt0(qh, "Fd-cdd-in")
            set_u32(qh, QH_CDDinput, 1)
        elif key == c_("D"):
            opt0(qh, "FD-cdd-out")
            set_u32(qh, QH_CDDoutput, 1)
        elif key == c_("F"):
            opt0(qh, "FFacets-xridge")
            appendprint(qh, PRINTfacets_xridge)
        elif key == c_("i"):
            opt0(qh, "Finner")
            appendprint(qh, PRINTinner)
        elif key == c_("I"):
            opt0(qh, "FIDs")
            appendprint(qh, PRINTids)
        elif key == c_("m"):
            opt0(qh, "Fmerges")
            appendprint(qh, PRINTmerges)
        elif key == c_("M"):
            opt0(qh, "FMaple")
            appendprint(qh, PRINTmaple)
        elif key == c_("n"):
            opt0(qh, "Fneighbors")
            appendprint(qh, PRINTneighbors)
        elif key == c_("N"):
            opt0(qh, "FNeighbors-vertex")
            appendprint(qh, PRINTvneighbors)
        elif key == c_("o"):
            opt0(qh, "Fouter")
            appendprint(qh, PRINTouter)
        elif key == c_("O"):
            if u32(qh, QH_PRINToptions1st):
                opt0(qh, "FOptions")
                appendprint(qh, PRINToptions)
            else:
                set_u32(qh, QH_PRINToptions1st, 1)
        elif key == c_("p"):
            opt0(qh, "Fpoint-intersect")
            appendprint(qh, PRINTpointintersect)
        elif key == c_("P"):
            opt0(qh, "FPoint-nearest")
            appendprint(qh, PRINTpointnearest)
        elif key == c_("Q"):
            opt0(qh, "FQhull")
            appendprint(qh, PRINTqhull)
        elif key == c_("s"):
            opt0(qh, "Fsummary")
            appendprint(qh, PRINTsummary)
        elif key == c_("S"):
            opt0(qh, "FSize")
            appendprint(qh, PRINTsize)
            set_u32(qh, QH_GETarea, 1)
        elif key == c_("t"):
            opt0(qh, "Ftriangles")
            appendprint(qh, PRINTtriangles)
        elif key == c_("v"):
            # option set in qh_initqhull_globals
            appendprint(qh, PRINTvertices)
        elif key == c_("V"):
            opt0(qh, "FVertex-average")
            appendprint(qh, PRINTaverage)
        elif key == c_("x"):
            opt0(qh, "Fxtremes")
            appendprint(qh, PRINTextremes)
        else:
            s -= 1
            fprintf(qh, 7012, cptr(ferr(qh)), cformat("qhull option warning: unknown 'F' output option 'F%c', skip to next space\n"), Int32(sch(s)))
            lastwarning = s - 1
            skip_option(qh, s)


def initflags_G(qh: UInt64, mut s: UInt64, mut lastwarning: UInt64) raises QhullFailure:
    """The 'G' Geomview options of qh_initflags."""
    while ch(s) and not isspace(ch(s)):
        var key = ch(s)
        s += 1
        if key == c_("a"):
            opt0(qh, "Gall-points")
            set_u32(qh, QH_PRINTdots, 1)
        elif key == c_("c"):
            opt0(qh, "Gcentrums")
            set_u32(qh, QH_PRINTcentrums, 1)
        elif key == c_("h"):
            opt0(qh, "Gintersections")
            set_u32(qh, QH_DOintersections, 1)
        elif key == c_("i"):
            opt0(qh, "Ginner")
            set_u32(qh, QH_PRINTinner, 1)
        elif key == c_("n"):
            opt0(qh, "Gno-planes")
            set_u32(qh, QH_PRINTnoplanes, 1)
        elif key == c_("o"):
            opt0(qh, "Gouter")
            set_u32(qh, QH_PRINTouter, 1)
        elif key == c_("p"):
            opt0(qh, "Gpoints")
            set_u32(qh, QH_PRINTcoplanar, 1)
        elif key == c_("r"):
            opt0(qh, "Gridges")
            set_u32(qh, QH_PRINTridges, 1)
        elif key == c_("t"):
            opt0(qh, "Gtransparent")
            set_u32(qh, QH_PRINTtransparent, 1)
        elif key == c_("v"):
            opt0(qh, "Gvertices")
            set_u32(qh, QH_PRINTspheres, 1)
        elif key == c_("D"):
            if not isdigit(ch(s)):
                fprintf(qh, 7004, cptr(ferr(qh)), cformat("qhull option warning: missing dimension for option 'GDn'\n"))
                lastwarning = s - 2
            else:
                if i32(qh, QH_DROPdim) >= 0:
                    fprintf(qh, 7013, cptr(ferr(qh)), cformat("qhull option warning: can only drop one dimension.  Previous 'GD%d' ignored\n"), Int32(i32(qh, QH_DROPdim)))
                    lastwarning = s - 2
                set_i32(qh, QH_DROPdim, strtol_s(s))
                opt_i(qh, "GDrop-dim", QH_DROPdim)
        else:
            s -= 1
            fprintf(qh, 7014, cptr(ferr(qh)), cformat("qhull option warning: unknown 'G' geomview option 'G%c', skip to next space\n"), Int32(sch(s)))
            lastwarning = s - 1
            skip_option(qh, s)


def initflags_P(qh: UInt64, mut s: UInt64, mut lastwarning: UInt64) raises QhullFailure:
    """The 'P' print options of qh_initflags."""
    while ch(s) and not isspace(ch(s)):
        var key = ch(s)
        s += 1
        if key == c_("d") or key == c_("D"):  # see qh_initthresholds()
            var i = strtol_s(s)
            var r: Float64 = 0
            if ch(s) == c_(":"):
                s += 1
                r = strtod_s(s)
            if key == c_("d"):
                opt_lir(qh, "Pdrop-facets-dim-less", i, r)
            else:
                opt_lir(qh, "PDrop-facets-dim-more", i, r)
        elif key == c_("g"):
            opt0(qh, "Pgood-facets")
            set_u32(qh, QH_PRINTgood, 1)
        elif key == c_("G"):
            opt0(qh, "PGood-facet-neighbors")
            set_u32(qh, QH_PRINTneighbors, 1)
        elif key == c_("o"):
            opt0(qh, "Poutput-forced")
            set_u32(qh, QH_FORCEoutput, 1)
        elif key == c_("p"):
            opt0(qh, "Pprecision-ignore")
            set_u32(qh, QH_PRINTprecision, 0)
        elif key == c_("A"):
            if not isdigit(ch(s)):
                fprintf(qh, 7006, cptr(ferr(qh)), cformat("qhull option warning: missing facet count for keep area option 'PAn'\n"))
                lastwarning = s - 2
            else:
                set_i32(qh, QH_KEEParea, strtol_s(s))
                opt_i(qh, "PArea-keep", QH_KEEParea)
                set_u32(qh, QH_GETarea, 1)
        elif key == c_("F"):
            if not isdigit(ch(s)):
                fprintf(qh, 7010, cptr(ferr(qh)), cformat("qhull option warning: missing facet area for option 'PFn'\n"))
                lastwarning = s - 2
            else:
                set_f64(qh, QH_KEEPminArea, strtod_s(s))
                opt_r(qh, "PFacet-area-keep", QH_KEEPminArea)
                set_u32(qh, QH_GETarea, 1)
        elif key == c_("M"):
            if not isdigit(ch(s)):
                fprintf(qh, 7090, cptr(ferr(qh)), cformat("qhull option warning: missing merge count for option 'PMn'\n"))
                lastwarning = s - 2
            else:
                set_i32(qh, QH_KEEPmerge, strtol_s(s))
                opt_i(qh, "PMerge-keep", QH_KEEPmerge)
        else:
            s -= 1
            fprintf(qh, 7015, cptr(ferr(qh)), cformat("qhull option warning: unknown 'P' print option 'P%c', skip to next space\n"), Int32(sch(s)))
            lastwarning = s - 1
            skip_option(qh, s)


def initflags_Qbound(qh: UInt64, mut s: UInt64, mut t: UInt64, key: UInt8, mut lastproject: Int32) raises QhullFailure:
    """Options 'Qbk', 'QBk', 'QbB' and 'Qbb' of qh_initflags (the bounds are set by qh_initthresholds)."""
    if key == c_("b") and ch(s) == c_("B"):
        s += 1
        var r = qh_DEFAULTbox
        set_u32(qh, QH_SCALEinput, 1)
        opt_lr(qh, "QbBound-unit-box", r)
        return
    if key == c_("b") and ch(s) == c_("b"):
        s += 1
        set_u32(qh, QH_SCALElast, 1)
        opt0(qh, "Qbbound-last")
        return
    var k = strtol_s(s)
    var r = 0.0
    var wasproject = False
    if ch(s) == c_(":"):
        s += 1
        r = strtod_s(s)
        if r == 0.0:
            t = s  # need true dimension for memory allocation
            while ch(t) and not isspace(ch(t)):
                var c = ch(t)
                t += 1
                if toupper(c) != c_("B"):
                    continue
                if k != strtol_s(t):
                    continue
                var colon = ch(t)
                t += 1
                if colon != c_(":"):
                    continue
                if strtod_s(t) == 0.0:
                    set_i32(qh, QH_PROJECTinput, i32(qh, QH_PROJECTinput) + 1)
                    if tracing(qh, 2):
                        fprintf(qh, 2004, cptr(ferr(qh)), cformat("qh_initflags: project dimension %d\n"), Int32(k))
                    opt_li(qh, "Qb-project-dim", k)
                    wasproject = True
                    lastproject = k
                    break
    if not wasproject:
        if lastproject == k and r == 0.0:
            lastproject = -1  # doesn't catch all possible sequences
        elif key == c_("b"):
            set_u32(qh, QH_SCALEinput, 1)
            if r == 0.0:
                r = -qh_DEFAULTbox
            opt_lir(qh, "Qbound-dim-low", k, r)
        else:
            set_u32(qh, QH_SCALEinput, 1)
            if r == 0.0:
                r = qh_DEFAULTbox
            opt_lir(qh, "QBound-dim-high", k, r)


def initflags_Q1(qh: UInt64, mut s: UInt64, mut lastwarning: UInt64) raises QhullFailure:
    """Options 'Q1' and 'Q1n' of qh_initflags."""
    if not isdigit(ch(s)):
        opt0(qh, "Q1-angle-merge")
        set_u32(qh, QH_ANGLEmerge, 1)
        return
    var key = ch(s)
    s += 1
    if key == c_("0"):
        opt0(qh, "Q10-no-narrow")
        set_u32(qh, QH_NOnarrow, 1)
    elif key == c_("1"):
        opt0(qh, "Q11-trinormals Qtriangulate")
        set_u32(qh, QH_TRInormals, 1)
        set_u32(qh, QH_TRIangulate, 1)
    elif key == c_("2"):
        opt0(qh, "Q12-allow-wide")
        set_u32(qh, QH_ALLOWwide, 1)
    elif key == c_("4"):
        opt0(qh, "Q14-merge-pinched-vertices")
        set_u32(qh, QH_MERGEpinched, 1)
    elif key == c_("7"):
        opt0(qh, "Q17-check-duplicates")
        set_u32(qh, QH_CHECKduplicates, 1)
    else:
        s -= 1
        fprintf(qh, 7016, cptr(ferr(qh)), cformat("qhull option warning: unknown 'Q' qhull option 'Q1%c', skip to next space\n"), Int32(sch(s)))
        lastwarning = s - 1
        skip_option(qh, s)


def initflags_Q(qh: UInt64, mut s: UInt64, mut t: UInt64, mut lastwarning: UInt64) raises QhullFailure:
    """The 'Q' qhull options of qh_initflags."""
    var lastproject: Int32 = -1
    while ch(s) and not isspace(ch(s)):
        var key = ch(s)
        s += 1
        if key == c_("a"):
            opt0(qh, "Qallow-short")
            set_u32(qh, QH_ALLOWshort, 1)
        elif key == c_("b") or key == c_("B"):  # handled by qh_initthresholds
            initflags_Qbound(qh, s, t, key, lastproject)
        elif key == c_("c"):
            opt0(qh, "Qcoplanar-keep")
            set_u32(qh, QH_KEEPcoplanar, 1)
        elif key == c_("f"):
            opt0(qh, "Qfurthest-outside")
            set_u32(qh, QH_BESToutside, 1)
        elif key == c_("g"):
            opt0(qh, "Qgood-facets-only")
            set_u32(qh, QH_ONLYgood, 1)
        elif key == c_("i"):
            opt0(qh, "Qinterior-keep")
            set_u32(qh, QH_KEEPinside, 1)
        elif key == c_("m"):
            opt0(qh, "Qmax-outside-only")
            set_u32(qh, QH_ONLYmax, 1)
        elif key == c_("r"):
            opt0(qh, "Qrandom-outside")
            set_u32(qh, QH_RANDOMoutside, 1)
        elif key == c_("s"):
            opt0(qh, "Qsearch-initial-simplex")
            set_u32(qh, QH_ALLpoints, 1)
        elif key == c_("t"):
            opt0(qh, "Qtriangulate")
            set_u32(qh, QH_TRIangulate, 1)
        elif key == c_("T"):
            opt0(qh, "QTestPoints")
            if not isdigit(ch(s)):
                fprintf(qh, 7091, cptr(ferr(qh)), cformat("qhull option warning: missing number of test points for option 'QTn'\n"))
                lastwarning = s - 2
            else:
                set_i32(qh, QH_TESTpoints, strtol_s(s))
                opt_i(qh, "QTestPoints", QH_TESTpoints)
        elif key == c_("u"):
            opt0(qh, "QupperDelaunay")
            set_u32(qh, QH_UPPERdelaunay, 1)
        elif key == c_("v"):
            opt0(qh, "Qvertex-neighbors-convex")
            set_u32(qh, QH_TESTvneighbors, 1)
        elif key == c_("x"):
            opt0(qh, "Qxact-merge")
            set_u32(qh, QH_MERGEexact, 1)
        elif key == c_("z"):
            opt0(qh, "Qz-infinity-point")
            set_u32(qh, QH_ATinfinity, 1)
        elif key == c_("0"):
            opt0(qh, "Q0-no-premerge")
            set_u32(qh, QH_NOpremerge, 1)
        elif key == c_("1"):
            initflags_Q1(qh, s, lastwarning)
        elif key == c_("2") or key == c_("3"):
            if key == c_("2"):
                opt0(qh, "Q2-no-merge-independent")
                set_u32(qh, QH_MERGEindependent, 0)
            else:
                opt0(qh, "Q3-no-merge-vertices")
                set_u32(qh, QH_MERGEvertices, 0)
            # LABELcheckdigit
            if isdigit(ch(s)):
                fprintf(qh, 7017, cptr(ferr(qh)), cformat("qhull option warning: can not follow '1', '2', or '3' with a digit.  'Q%c%c' skipped\n"), Int32(sch(s - 1)), Int32(sch(s)))
                lastwarning = s - 2
                s += 1
        elif key == c_("4"):
            opt0(qh, "Q4-avoid-old-into-new")
            set_u32(qh, QH_AVOIDold, 1)
        elif key == c_("5"):
            opt0(qh, "Q5-no-check-outer")
            set_u32(qh, QH_SKIPcheckmax, 1)
        elif key == c_("6"):
            opt0(qh, "Q6-no-concave-merge")
            set_u32(qh, QH_SKIPconvex, 1)
        elif key == c_("7"):
            opt0(qh, "Q7-no-breadth-first")
            set_u32(qh, QH_VIRTUALmemory, 1)
        elif key == c_("8"):
            opt0(qh, "Q8-no-near-inside")
            set_u32(qh, QH_NOnearinside, 1)
        elif key == c_("9"):
            opt0(qh, "Q9-pick-furthest")
            set_u32(qh, QH_PICKfurthest, 1)
        elif key == c_("G"):
            var i = strtol_t(s, t)
            if i32(qh, QH_GOODpoint):
                fprintf(qh, 7018, cptr(ferr(qh)), cformat("qhull option warning: good point already defined for option 'QGn'.  Ignored\n"))
                lastwarning = s - 2
            elif s == t:
                fprintf(qh, 7019, cptr(ferr(qh)), cformat("qhull option warning: missing good point id for option 'QGn'.  Ignored\n"))
                lastwarning = s - 2
            elif i < 0 or ch(s) == c_("-"):
                set_i32(qh, QH_GOODpoint, i - 1)
                opt_li(qh, "QGood-if-dont-see-point", i)
            else:
                set_i32(qh, QH_GOODpoint, i + 1)
                opt_li(qh, "QGood-if-see-point", i)
            s = t
        elif key == c_("J"):
            if not isdigit(ch(s)) and ch(s) != c_("-"):
                set_f64(qh, QH_JOGGLEmax, 0.0)
            else:
                set_f64(qh, QH_JOGGLEmax, strtod_s(s))
                opt_r(qh, "QJoggle", QH_JOGGLEmax)
        elif key == c_("R"):
            if not isdigit(ch(s)) and ch(s) != c_("-"):
                fprintf(qh, 7020, cptr(ferr(qh)), cformat("qhull option warning: missing random seed for option 'QRn'\n"))
                lastwarning = s - 2
            else:
                var i = strtol_s(s)
                set_i32(qh, QH_ROTATErandom, i)
                if i > 0:
                    opt_li(qh, "QRotate-id", i)
                elif i < -1:
                    opt_li(qh, "QRandom-seed", i)
        elif key == c_("V"):
            var i = strtol_t(s, t)
            if i32(qh, QH_GOODvertex):
                fprintf(qh, 7021, cptr(ferr(qh)), cformat("qhull option warning: good vertex already defined for option 'QVn'.  Ignored\n"))
                lastwarning = s - 2
            elif s == t:
                fprintf(qh, 7022, cptr(ferr(qh)), cformat("qhull option warning: no good point id given for option 'QVn'.  Ignored\n"))
                lastwarning = s - 2
            elif i < 0:
                set_i32(qh, QH_GOODvertex, i - 1)
                opt_li(qh, "QV-good-facets-not-point", i)
            else:
                opt_li(qh, "QV-good-facets-point", i)
                set_i32(qh, QH_GOODvertex, i + 1)
            s = t
        elif key == c_("w"):
            opt0(qh, "Qwarn-allow")
            set_u32(qh, QH_ALLOWwarning, 1)
        else:
            s -= 1
            fprintf(qh, 7023, cptr(ferr(qh)), cformat("qhull option warning: unknown 'Q' qhull option 'Q%c', skip to next space\n"), Int32(sch(s)))
            lastwarning = s - 1
            skip_option(qh, s)


def initflags_TI(qh: UInt64, mut s: UInt64) raises QhullFailure:
    """Option 'TI file' of qh_initflags: reopens stdin."""
    while isspace(ch(s)):
        s += 1
    var t = skipfilename(qh, s)
    var filename = Array[UInt8, FILENAMElen](fill=0)
    copyfilename(qh, UInt64(Int(filename.unsafe_ptr())), Int32(FILENAMElen), s,
                                              Int32(truncate_offset(t - s)))
    s = t
    var stdin = stdin_file()
    if not external_call["freopen", UInt64](UInt64(Int(filename.unsafe_ptr())), cstr("r"), stdin):
        fprintf_buffer(qh, ferr(qh), 6041, "qhull option error: cannot open 'TI' file \"%s\"\n", out_ptr(filename))
        errexit(qh, qh_ERRinput)
    else:
        opt0(qh, "TInput-file")
        option_buffer(qh, out_ptr(filename))


def initflags_TO(qh: UInt64, mut s: UInt64, mut lastwarning: UInt64) raises QhullFailure:
    """Option 'TO file' of qh_initflags: reopens qh.fout."""
    while isspace(ch(s)):
        s += 1
    var t = skipfilename(qh, s)
    var filename = Array[UInt8, FILENAMElen](fill=0)
    copyfilename(qh, UInt64(Int(filename.unsafe_ptr())), Int32(FILENAMElen), s,
                                              Int32(truncate_offset(t - s)))
    if not ptr(qh, QH_fout):
        fprintf(qh, 7092, cptr(ferr(qh)), cformat("qhull option warning: qh.fout was not set by caller of qh_initflags.  Cannot use option 'TO' to redirect output.  Ignoring option 'TO'\n"))
        lastwarning = s - 2
    elif not external_call["freopen", UInt64](UInt64(Int(filename.unsafe_ptr())), cstr("w"), ptr(qh, QH_fout)):
        fprintf_buffer(qh, ferr(qh), 6044, "qhull option error: cannot open file \"%s\" for writing as option 'TO'.  It is already in use or read-only\n",
                       out_ptr(filename))
        errexit(qh, qh_ERRinput)
    else:
        opt0(qh, "TOutput-file")
        option_buffer(qh, out_ptr(filename))
    s = t


def initflags_T(qh: UInt64, mut s: UInt64, mut t: UInt64, mut lastwarning: UInt64) raises QhullFailure:
    """The 'T' trace options of qh_initflags."""
    while ch(s) and not isspace(ch(s)):
        if isdigit(ch(s)) or ch(s) == c_("-"):
            set_i32(qh, QH_IStracing, strtol_s(s))
            continue
        var key = ch(s)
        s += 1
        if key == c_("a"):
            opt0(qh, "Tannotate-output")
            set_u32(qh, QH_ANNOTATEoutput, 1)
        elif key == c_("c"):
            opt0(qh, "Tcheck-frequently")
            set_u32(qh, QH_CHECKfrequently, 1)
        elif key == c_("f"):
            opt0(qh, "Tflush")
            set_u32(qh, QH_FLUSHprint, 1)
        elif key == c_("s"):
            opt0(qh, "Tstatistics")
            set_u32(qh, QH_PRINTstatistics, 1)
        elif key == c_("v"):
            opt0(qh, "Tverify")
            set_u32(qh, QH_VERIFYoutput, 1)
        elif key == c_("z"):
            if ferr(qh) == FILEstderr:
                # The C++ interface captures the output in qh_fprint_qhull()
                opt0(qh, "Tz-stdout")
                set_u32(qh, QH_USEstdout, 1)
            elif not ptr(qh, QH_fout):
                fprintf(qh, 7024, cptr(ferr(qh)), cformat("qhull option warning: output file undefined(stdout).  Option 'Tz' ignored.\n"))
                lastwarning = s - 2
            else:
                opt0(qh, "Tz-stdout")
                set_u32(qh, QH_USEstdout, 1)
                set_ptr(qh, QH_ferr, ptr(qh, QH_fout))
                set_ptr(qh, QHMEM_FERR, ptr(qh, QH_fout))
        elif key == c_("C"):
            if not isdigit(ch(s)):
                fprintf(qh, 7025, cptr(ferr(qh)), cformat("qhull option warning: missing point id for cone for trace option 'TCn'\n"))
                lastwarning = s - 2
            else:
                var i = strtol_s(s)
                opt_li(qh, "TCone-stop", i)
                set_i32(qh, QH_STOPcone, i + 1)
        elif key == c_("F"):
            if not isdigit(ch(s)):
                fprintf(qh, 7026, cptr(ferr(qh)), cformat("qhull option warning: missing frequency count for trace option 'TFn'\n"))
                lastwarning = s - 2
            else:
                set_i32(qh, QH_REPORTfreq, strtol_s(s))
                opt_i(qh, "TFacet-log", QH_REPORTfreq)
                set_i32(qh, QH_REPORTfreq2, i32(qh, QH_REPORTfreq) // 2)  # for tracemerging(); REPORTfreq >= 0
        elif key == c_("I"):
            initflags_TI(qh, s)
        elif key == c_("O"):
            initflags_TO(qh, s, lastwarning)
        elif key == c_("A"):
            if not isdigit(ch(s)):
                fprintf(qh, 7093, cptr(ferr(qh)), cformat("qhull option warning: missing count of added points for trace option 'TAn'\n"))
                lastwarning = s - 2
            else:
                var i = strtol_t(s, t)
                set_i32(qh, QH_STOPadd, i + 1)
                opt_li(qh, "TA-stop-add", i)
            s = t
        elif key == c_("P"):
            if ch(s) == c_("-"):
                if ch(s + 1) == c_("1") and not isdigit(ch(s + 2)):
                    s += 2
                    set_i32(qh, QH_TRACEpoint, qh_IDunknown)  # qh_buildhull done
                    opt_i(qh, "Trace-point", QH_TRACEpoint)
                else:
                    fprintf(qh, 7100, cptr(ferr(qh)), cformat("qhull option warning: negative point id for trace option 'TPn'.  Expecting 'TP-1' for tracing after qh_buildhull and qh_postmerge\n"))
                    lastwarning = s - 2
                    s += 1
                    while isdigit(ch(s)):  # skip digits
                        s += 1
            elif not isdigit(ch(s)):
                fprintf(qh, 7029, cptr(ferr(qh)), cformat("qhull option warning: missing point id or -1 for trace option 'TPn'\n"))
                lastwarning = s - 2
            else:
                set_i32(qh, QH_TRACEpoint, strtol_s(s))
                opt_i(qh, "Trace-point", QH_TRACEpoint)
        elif key == c_("M"):
            if not isdigit(ch(s)):
                fprintf(qh, 7030, cptr(ferr(qh)), cformat("qhull option warning: missing merge id for trace option 'TMn'\n"))
                lastwarning = s - 2
            else:
                set_i32(qh, QH_TRACEmerge, strtol_s(s))
                opt_i(qh, "Trace-merge", QH_TRACEmerge)
        elif key == c_("R"):
            if not isdigit(ch(s)):
                fprintf(qh, 7031, cptr(ferr(qh)), cformat("qhull option warning: missing rerun count for trace option 'TRn'\n"))
                lastwarning = s - 2
            else:
                set_i32(qh, QH_RERUN, strtol_s(s))
                opt_i(qh, "TRerun", QH_RERUN)
        elif key == c_("V"):
            var i = strtol_t(s, t)
            if s == t:
                fprintf(qh, 7032, cptr(ferr(qh)), cformat("qhull option warning: missing furthest point id for trace option 'TVn'\n"))
                lastwarning = s - 2
            elif i < 0:
                set_i32(qh, QH_STOPpoint, i - 1)
                opt_li(qh, "TV-stop-before-point", i)
            else:
                set_i32(qh, QH_STOPpoint, i + 1)
                opt_li(qh, "TV-stop-after-point", i)
            s = t
        elif key == c_("W"):
            if not isdigit(ch(s)):
                fprintf(qh, 7033, cptr(ferr(qh)), cformat("qhull option warning: missing max width for trace option 'TWn'\n"))
                lastwarning = s - 2
            else:
                set_f64(qh, QH_TRACEdist, strtod_s(s))
                opt_r(qh, "TWide-trace", QH_TRACEdist)
        else:
            s -= 1
            fprintf(qh, 7034, cptr(ferr(qh)), cformat("qhull option warning: unknown 'T' trace option 'T%c', skip to next space\n"), Int32(sch(s)))
            lastwarning = s - 2
            skip_option(qh, s)


def initqhull_buffers(qh: UInt64) raises QhullFailure:
    """qh_initqhull_buffers: allocates the global memory buffers (must match qh_freebuffers)."""
    var lastsize = i32(qh, QHMEM_LASTSIZE)
    var tempsize = cdiv(lastsize - SETT_SIZE, SETelemsize)
    set_i32(qh, QH_TEMPsize, tempsize)
    if tempsize <= 0 or tempsize > lastsize:
        set_i32(qh, QH_TEMPsize, 8)  # e.g., if qh_NOmem
    set_ptr(qh, QH_other_points, set_new(qh, i32(qh, QH_TEMPsize)))
    set_ptr(qh, QH_del_vertices, set_new(qh, i32(qh, QH_TEMPsize)))
    set_ptr(qh, QH_coplanarfacetset, set_new(qh, i32(qh, QH_TEMPsize)))
    set_ptr(qh, QH_NEARzero, mem_alloc(qh, i32(qh, QH_hull_dim) * 8))
    set_ptr(qh, QH_lower_threshold, mem_alloc(qh, (i32(qh, QH_input_dim) + 1) * 8))
    set_ptr(qh, QH_upper_threshold, mem_alloc(qh, (i32(qh, QH_input_dim) + 1) * 8))
    set_ptr(qh, QH_lower_bound, mem_alloc(qh, (i32(qh, QH_input_dim) + 1) * 8))
    set_ptr(qh, QH_upper_bound, mem_alloc(qh, (i32(qh, QH_input_dim) + 1) * 8))
    var k = i32(qh, QH_input_dim) + 1
    while k:  # duplicated in qh_initqhull_buffers and qh_clear_outputflags
        k -= 1
        store[Float64](real_at(ptr(qh, QH_lower_threshold), k), -REALmax)
        store[Float64](real_at(ptr(qh, QH_upper_threshold), k), REALmax)
        store[Float64](real_at(ptr(qh, QH_lower_bound), k), -REALmax)
        store[Float64](real_at(ptr(qh, QH_upper_bound), k), REALmax)
    var hull_dim = i32(qh, QH_hull_dim)
    set_ptr(qh, QH_gm_matrix, mem_alloc(qh, (hull_dim + 1) * hull_dim * 8))
    set_ptr(qh, QH_gm_row, mem_alloc(qh, (i32(qh, QH_hull_dim) + 1) * 8))


@inline(.always)
def cdiv(a: Int32, b: Int32) -> Int32:
    """a / b for int: truncates toward zero."""
    var q = a // b
    if q < 0 and q * b != a:
        q += 1
    return q


def initqhull_globals(qh: UInt64, points: UInt64, numpoints: Int32, dim: Int32, ismalloc: UInt32) raises QhullFailure:
    """qh_initqhull_globals: initializes the globals for the points, checks and derives the option flags and
    seeds the random numbers."""
    var extra: Int32 = 0
    if tracing(qh, 0):
        fprintf(qh, 13, cptr(ferr(qh)), cformat("qh_initqhull_globals: for %s | %s\n"), cptr(addr(qh, QH_rbox_command)), cptr(addr(qh, QH_qhull_command)))
    if numpoints < 1 or numpoints > qh_POINTSmax:
        fprintf(qh, 6412, cptr(ferr(qh)), cformat("qhull input error (qh_initqhull_globals): expecting between 1 and %d points.  Got %d %d-d points\n"), Int32(qh_POINTSmax), Int32(numpoints), Int32(dim))
        errexit(qh, qh_ERRinput)
        # same error message in qh_readpoints
    set_u32(qh, QH_POINTSmalloc, ismalloc)
    set_ptr(qh, QH_first_point, points)
    set_i32(qh, QH_num_points, numpoints)
    set_i32(qh, QH_input_dim, dim)
    set_i32(qh, QH_hull_dim, dim)
    if (not u32(qh, QH_NOpremerge) and not u32(qh, QH_MERGEexact) and not u32(qh, QH_PREmerge)
            and f64(qh, QH_JOGGLEmax) > REALmax / 2):
        set_u32(qh, QH_MERGING, 1)
        if i32(qh, QH_hull_dim) <= 4:
            set_u32(qh, QH_PREmerge, 1)
            opt0(qh, "_pre-merge")
        else:
            set_u32(qh, QH_MERGEexact, 1)
            opt0(qh, "Qxact-merge")
    elif u32(qh, QH_MERGEexact):
        set_u32(qh, QH_MERGING, 1)
    if u32(qh, QH_NOpremerge) and (u32(qh, QH_MERGEexact) or u32(qh, QH_PREmerge)):
        fprintf(qh, 7095, cptr(ferr(qh)), cformat("qhull option warning: 'Q0-no-premerge' ignored due to exact merge ('Qx') or pre-merge ('C-n' or 'A-n')\n"))
    if (u32(qh, QH_TRIangulate) and f64(qh, QH_JOGGLEmax) < REALmax / 2 and not u32(qh, QH_PREmerge)
            and not u32(qh, QH_POSTmerge) and u32(qh, QH_PRINTprecision)):
        fprintf(qh, 7038, cptr(ferr(qh)), cformat("qhull option warning: joggle ('QJ') produces simplicial output (i.e., triangles in 2-D).  Unless merging is requested, option 'Qt' has no effect\n"))
    if (f64(qh, QH_JOGGLEmax) < REALmax / 2 and u32(qh, QH_DELAUNAY) and not u32(qh, QH_SCALEinput)
            and not u32(qh, QH_SCALElast)):
        set_u32(qh, QH_SCALElast, 1)
        opt0(qh, "Qbbound-last-qj")
    if (u32(qh, QH_MERGING) and not u32(qh, QH_POSTmerge) and f64(qh, QH_premerge_cos) > REALmax / 2
            and f64(qh, QH_premerge_centrum) == 0.0):
        set_u32(qh, QH_ZEROcentrum, 1)
        set_u32(qh, QH_ZEROall_ok, 1)
        opt0(qh, "_zero-centrum")
    if f64(qh, QH_JOGGLEmax) < REALmax / 2 and REALepsilon > 2e-8 and u32(qh, QH_PRINTprecision):
        fprintf(qh, 7039, cptr(ferr(qh)), cformat("qhull warning: real epsilon, %2.2g, is probably too large for joggle('QJn')\nRecompile with double precision reals(see user_r.h).\n"), Float64(REALepsilon))
    if u32(qh, QH_DELAUNAY) and u32(qh, QH_KEEPcoplanar) and not u32(qh, QH_KEEPinside):
        set_u32(qh, QH_KEEPinside, 1)
        opt0(qh, "Qinterior-keep")
    if u32(qh, QH_VORONOI) and not u32(qh, QH_DELAUNAY):
        fprintf(qh, 6038, cptr(ferr(qh)), cformat("qhull internal error (qh_initqhull_globals): if qh.VORONOI is set, qh.DELAUNAY must be set.  Qhull constructs the Delaunay triangulation in order to compute the Voronoi diagram\n"))
        errexit(qh, qh_ERRqhull)
    if u32(qh, QH_DELAUNAY) and u32(qh, QH_HALFspace):
        fprintf(qh, 6046, cptr(ferr(qh)), cformat("qhull option error: can not use Delaunay('d') or Voronoi('v') with halfspace intersection('H')\n"))
        errexit(qh, qh_ERRinput)
        # same error message in qh_readpoints
    if not u32(qh, QH_DELAUNAY) and (u32(qh, QH_UPPERdelaunay) or u32(qh, QH_ATinfinity)):
        fprintf(qh, 6047, cptr(ferr(qh)), cformat("qhull option error: use upper-Delaunay('Qu') or infinity-point('Qz') with Delaunay('d') or Voronoi('v')\n"))
        errexit(qh, qh_ERRinput)
    if u32(qh, QH_UPPERdelaunay) and u32(qh, QH_ATinfinity):
        fprintf(qh, 6048, cptr(ferr(qh)), cformat("qhull option error: can not use infinity-point('Qz') with upper-Delaunay('Qu')\n"))
        errexit(qh, qh_ERRinput)
    if u32(qh, QH_MERGEpinched) and u32(qh, QH_ONLYgood):
        fprintf(qh, 6362, cptr(ferr(qh)), cformat("qhull option error: can not use merge-pinched-vertices ('Q14') with good-facets-only ('Qg')\n"))
        errexit(qh, qh_ERRinput)
    if u32(qh, QH_MERGEpinched) and i32(qh, QH_hull_dim) == 2:
        if tracing(qh, 2):
            fprintf(qh, 2108, cptr(ferr(qh)), cformat("qh_initqhull_globals: disable qh.MERGEpinched for 2-d.  It has no effect"))
        set_u32(qh, QH_MERGEpinched, 0)
    if u32(qh, QH_SCALElast) and not u32(qh, QH_DELAUNAY) and u32(qh, QH_PRINTprecision):
        fprintf(qh, 7040, cptr(ferr(qh)), cformat("qhull option warning: option 'Qbb' (scale-last-coordinate) is normally used with 'd' or 'v'\n"))
    var docheckmax = not u32(qh, QH_SKIPcheckmax) and (u32(qh, QH_MERGING) or u32(qh, QH_APPROXhull))
    set_u32(qh, QH_DOcheckmax, bool_u32(docheckmax))
    var keepnearinside = (docheckmax and not (u32(qh, QH_KEEPinside) and u32(qh, QH_KEEPcoplanar))
                          and not u32(qh, QH_NOnearinside))
    set_u32(qh, QH_KEEPnearinside, bool_u32(keepnearinside))
    if u32(qh, QH_MERGING):
        set_i32(qh, QH_CENTERtype, AScentrum)
    elif u32(qh, QH_VORONOI):
        set_i32(qh, QH_CENTERtype, ASvoronoi)
    if u32(qh, QH_TESTvneighbors) and not u32(qh, QH_MERGING):
        fprintf(qh, 6049, cptr(ferr(qh)), cformat("qhull option error: test vertex neighbors('Qv') needs a merge option\n"))
        errexit(qh, qh_ERRinput)
    if i32(qh, QH_PROJECTinput) or (u32(qh, QH_DELAUNAY) and u32(qh, QH_PROJECTdelaunay)):
        set_i32(qh, QH_hull_dim, i32(qh, QH_hull_dim) - i32(qh, QH_PROJECTinput))
        if u32(qh, QH_DELAUNAY):
            set_i32(qh, QH_hull_dim, i32(qh, QH_hull_dim) + 1)
            if u32(qh, QH_ATinfinity):
                extra = 1
    if i32(qh, QH_hull_dim) <= 1:
        fprintf(qh, 6050, cptr(ferr(qh)), cformat("qhull error: dimension %d must be > 1\n"), Int32(i32(qh, QH_hull_dim)))
        errexit(qh, qh_ERRinput)
    var factorial = 1.0
    var k: Int32 = 2
    while k < i32(qh, QH_hull_dim):
        factorial *= Float64(k)
        k += 1
    set_f64(qh, QH_AREAfactor, 1.0 / factorial)
    if tracing(qh, 2):
        fprintf(qh, 2005, cptr(ferr(qh)), cformat("qh_initqhull_globals: initialize globals.  input_dim %d, numpoints %d, malloc? %d, projected %d to hull_dim %d\n"), Int32(i32(qh, QH_input_dim)), Int32(numpoints), Int32(ismalloc), Int32(i32(qh, QH_PROJECTinput)), Int32(i32(qh, QH_hull_dim)))
    set_i32(qh, QH_normal_size, i32(qh, QH_hull_dim) * 8)
    set_i32(qh, QH_center_size, i32(qh, QH_normal_size) - 8)
    var pointsneeded = i32(qh, QH_hull_dim) + 1
    if i32(qh, QH_hull_dim) > qh_DIMmergeVertex:
        set_u32(qh, QH_MERGEvertices, 0)
        opt0(qh, "Q3-no-merge-vertices-dim-high")
    if i32(qh, QH_GOODpoint):
        pointsneeded += 1
    if i32(qh, QH_RERUN) > 1:
        set_i32(qh, QH_TRACElastrun, i32(qh, QH_IStracing))  # qh_build_withrestart duplicates next conditional
        if i32(qh, QH_IStracing) and i32(qh, QH_IStracing) != -1:
            fprintf(qh, 8162, cptr(ferr(qh)), cformat("qh_initqhull_globals: trace last of TR%d runs at level %d\n"), Int32(i32(qh, QH_RERUN)), Int32(i32(qh, QH_IStracing)))
            set_i32(qh, QH_IStracing, 0)
    elif (i32(qh, QH_TRACEpoint) != qh_IDnone or f64(qh, QH_TRACEdist) < REALmax / 2
            or i32(qh, QH_TRACEmerge)):
        set_i32(qh, QH_TRACElevel, i32(qh, QH_IStracing) if i32(qh, QH_IStracing) else Int32(3))
        set_i32(qh, QH_IStracing, 0)
    if i32(qh, QH_ROTATErandom) == 0 or i32(qh, QH_ROTATErandom) == -1:
        var timedata = Array[Int64, 1](fill=0)
        var seed = Int32(external_call["time", Int64](out_ptr(timedata)))
        if i32(qh, QH_ROTATErandom) == -1:
            seed = -seed
            opt_li(qh, "QRandom-seed", seed)
        else:
            opt_li(qh, "QRotate-random", seed)
        set_i32(qh, QH_ROTATErandom, seed)
    var seed = i32(qh, QH_ROTATErandom)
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
            fprintf(qh, 8036, cptr(ferr(qh)), cformat("qhull configuration error (qh_RANDOMmax in user_r.h): random integer %d > qh_RANDOMmax (%.8g)\n"), Int32(randi), Float64(RANDOM_MAX))
            errexit(qh, qh_ERRinput)
    srand(qh, seed)
    randr = randr / 1000
    if randr < RANDOM_MAX * 0.1 or randr > RANDOM_MAX * 0.9:
        fprintf(qh, 8037, cptr(ferr(qh)), cformat("qhull configuration warning (qh_RANDOMmax in user_r.h): average of 1000 random integers (%.2g) is much different than expected (%.2g).  Is qh_RANDOMmax (%.2g) wrong?\n"), Float64(randr), Float64(RANDOM_MAX * 0.5), Float64(RANDOM_MAX))
    set_f64(qh, QH_RANDOMa, 2.0 * f64(qh, QH_RANDOMfactor) / RANDOM_MAX)
    set_f64(qh, QH_RANDOMb, 1.0 - f64(qh, QH_RANDOMfactor))
    if Float64(HASHfactor) < 1.1:
        fprintf(qh, 6052, cptr(ferr(qh)), cformat("qhull internal error (qh_initqhull_globals): qh_HASHfactor %d must be at least 1.1.  Qhull uses linear hash probing\n"), Int32(HASHfactor))
        errexit(qh, qh_ERRqhull)
    if numpoints + extra < pointsneeded:
        fprintf(qh, 6214, cptr(ferr(qh)), cformat("qhull input error: not enough points(%d) to construct initial simplex (need %d)\n"), Int32(numpoints), Int32(pointsneeded))
        errexit(qh, qh_ERRinput)
    initqhull_outputflags(qh)


def initqhull_mem(qh: UInt64) raises QhullFailure:
    """qh_initqhull_mem: initializes mem_r.c for qhull (the quick sizes depend on qh.hull_dim)."""
    var numsizes: Int32 = 8 + 10
    mem_initbuffers(qh, i32(qh, QH_IStracing), MEMalign, numsizes, MEMbufsize, MEMinitbuf)
    mem_size(qh, VERTEXT_SIZE)
    if u32(qh, QH_MERGING):
        mem_size(qh, RIDGET_SIZE)
        mem_size(qh, MERGET_SIZE)
    mem_size(qh, FACETT_SIZE)
    var i = SETT_SIZE + (i32(qh, QH_hull_dim) - 1) * SETelemsize  # ridge.vertices
    mem_size(qh, i)
    mem_size(qh, i32(qh, QH_normal_size))  # normal
    i += SETelemsize  # facet.vertices, .ridges, .neighbors
    mem_size(qh, i)
    user_memsizes(qh)
    mem_setup(qh)


def initqhull_outputflags(qh: UInt64) raises QhullFailure:
    """qh_initqhull_outputflags: checks and adjusts the output flags."""
    var printgeom = False
    var printmath = False
    var printcoplanar = False
    if tracing(qh, 3):
        fprintf(qh, 3024, cptr(ferr(qh)), cformat("qh_initqhull_outputflags: %s\n"), cptr(addr(qh, QH_qhull_command)))
    if not (u32(qh, QH_PRINTgood) or u32(qh, QH_PRINTneighbors)):
        if (u32(qh, QH_DELAUNAY) or i32(qh, QH_KEEParea) or f64(qh, QH_KEEPminArea) < REALmax / 2
                or i32(qh, QH_KEEPmerge)
                or (not u32(qh, QH_ONLYgood) and (i32(qh, QH_GOODvertex) or i32(qh, QH_GOODpoint)))):
            set_u32(qh, QH_PRINTgood, 1)
            opt0(qh, "Pgood")
    if u32(qh, QH_PRINTtransparent):
        if (i32(qh, QH_hull_dim) != 4 or not u32(qh, QH_DELAUNAY) or u32(qh, QH_VORONOI)
                or i32(qh, QH_DROPdim) >= 0):
            fprintf(qh, 6215, cptr(ferr(qh)), cformat("qhull option error: transparent Delaunay('Gt') needs 3-d Delaunay('d') w/o 'GDn'\n"))
            errexit(qh, qh_ERRinput)
        set_i32(qh, QH_DROPdim, 3)
        set_u32(qh, QH_PRINTridges, 1)
    var i = qh_PRINTEND
    while i:
        i -= 1
        var format = print_at(qh, i)
        if format == PRINTgeom:
            printgeom = True
        elif format == PRINTmathematica or format == PRINTmaple:
            printmath = True
        elif format == PRINTcoplanars:
            printcoplanar = True
        elif format == PRINTpointnearest:
            printcoplanar = True
        elif format == PRINTpointintersect and not u32(qh, QH_HALFspace):
            fprintf(qh, 6053, cptr(ferr(qh)), cformat("qhull option error: option 'Fp' is only used for \nhalfspace intersection('Hn,n,n').\n"))
            errexit(qh, qh_ERRinput)
        elif format == PRINTtriangles and (u32(qh, QH_HALFspace) or u32(qh, QH_VORONOI)):
            fprintf(qh, 6054, cptr(ferr(qh)), cformat("qhull option error: option 'Ft' is not available for Voronoi vertices ('v') or halfspace intersection ('H')\n"))
            errexit(qh, qh_ERRinput)
        elif format == PRINTcentrums and u32(qh, QH_VORONOI):
            fprintf(qh, 6055, cptr(ferr(qh)), cformat("qhull option error: option 'FC' is not available for Voronoi vertices('v')\n"))
            errexit(qh, qh_ERRinput)
        elif format == PRINTvertices:
            if u32(qh, QH_VORONOI):
                opt0(qh, "Fvoronoi")
            else:
                opt0(qh, "Fvertices")
    if printcoplanar and u32(qh, QH_DELAUNAY) and f64(qh, QH_JOGGLEmax) < REALmax / 2:
        if u32(qh, QH_PRINTprecision):
            fprintf(qh, 7041, cptr(ferr(qh)), cformat("qhull option warning: 'QJ' (joggle) will usually prevent coincident input sites for options 'Fc' and 'FP'\n"))
    if printmath and (i32(qh, QH_hull_dim) > 3 or u32(qh, QH_VORONOI)):
        fprintf(qh, 6056, cptr(ferr(qh)), cformat("qhull option error: Mathematica and Maple output is only available for 2-d and 3-d convex hulls and 2-d Delaunay triangulations\n"))
        errexit(qh, qh_ERRinput)
    if printgeom:
        if i32(qh, QH_hull_dim) > 4:
            fprintf(qh, 6057, cptr(ferr(qh)), cformat("qhull option error: Geomview output is only available for 2-d, 3-d and 4-d\n"))
            errexit(qh, qh_ERRinput)
        if u32(qh, QH_PRINTnoplanes) and not (u32(qh, QH_PRINTcoplanar) + u32(qh, QH_PRINTcentrums)
                + u32(qh, QH_PRINTdots) + u32(qh, QH_PRINTspheres) + u32(qh, QH_DOintersections)
                + u32(qh, QH_PRINTridges)):
            fprintf(qh, 6058, cptr(ferr(qh)), cformat("qhull option error: no output specified for Geomview\n"))
            errexit(qh, qh_ERRinput)
        if u32(qh, QH_VORONOI) and (i32(qh, QH_hull_dim) > 3 or i32(qh, QH_DROPdim) >= 0):
            fprintf(qh, 6059, cptr(ferr(qh)), cformat("qhull option error: Geomview output for Voronoi diagrams only for 2-d\n"))
            errexit(qh, qh_ERRinput)
        # can not warn about furthest-site Geomview output: no lower_threshold
        if (i32(qh, QH_hull_dim) == 4 and i32(qh, QH_DROPdim) == -1
                and (u32(qh, QH_PRINTcoplanar) or u32(qh, QH_PRINTspheres) or u32(qh, QH_PRINTcentrums))):
            fprintf(qh, 7042, cptr(ferr(qh)), cformat("qhull option warning: coplanars, vertices, and centrums output not available for 4-d output(ignored).  Could use 'GDn' instead.\n"))
            set_u32(qh, QH_PRINTcentrums, 0)
            set_u32(qh, QH_PRINTspheres, 0)
            set_u32(qh, QH_PRINTcoplanar, 0)
    if not u32(qh, QH_KEEPcoplanar) and not u32(qh, QH_KEEPinside) and not u32(qh, QH_ONLYgood):
        if (u32(qh, QH_PRINTcoplanar) and u32(qh, QH_PRINTspheres)) or printcoplanar:
            if u32(qh, QH_QHULLfinished):
                fprintf(qh, 7072, cptr(ferr(qh)), cformat("qhull output warning: ignoring coplanar points, option 'Qc' was not set for the first run of qhull.\n"))
            else:
                set_u32(qh, QH_KEEPcoplanar, 1)
                opt0(qh, "Qcoplanar")
    set_i32(qh, QH_PRINTdim, i32(qh, QH_hull_dim))
    if i32(qh, QH_DROPdim) >= 0:  # after Geomview checks
        if i32(qh, QH_DROPdim) < i32(qh, QH_hull_dim):
            set_i32(qh, QH_PRINTdim, i32(qh, QH_PRINTdim) - 1)
            if not printgeom or i32(qh, QH_hull_dim) < 3:
                fprintf(qh, 7043, cptr(ferr(qh)), cformat("qhull option warning: drop dimension 'GD%d' is only available for 3-d/4-d Geomview\n"), Int32(i32(qh, QH_DROPdim)))
        else:
            set_i32(qh, QH_DROPdim, -1)
    elif u32(qh, QH_VORONOI):
        set_i32(qh, QH_DROPdim, i32(qh, QH_hull_dim) - 1)
        set_i32(qh, QH_PRINTdim, i32(qh, QH_hull_dim) - 1)


def initqhull_start(qh: UInt64, infile: UInt64, outfile: UInt64, errfile: UInt64) raises QhullFailure:
    """qh_initqhull_start: initializes the statistics, then qh_initqhull_start2."""
    initstatistics(qh)
    initqhull_start2(qh, infile, outfile, errfile)


def initqhull_start2(qh: UInt64, infile: UInt64, outfile: UInt64, errfile: UInt64) raises QhullFailure:
    """qh_initqhull_start2: clears qhT (except qh.qhmem and qh.qhstat) and sets the default values."""
    _ = external_call["clock", Int64]()  # qh_CPUclock: start the clock(for qh_clock).  One-shot.
    # memset is the same in qh_freeqhull() and qh_initqhull_start2()
    _ = external_call["memset", UInt64](qh, Int32(0), UInt64(QHT_CLEARsize))  # every field is 0, FALSE, NULL
    set_u32(qh, QH_NOerrexit, 1)
    set_i32(qh, QH_DROPdim, -1)
    set_ptr(qh, QH_ferr, errfile)
    set_ptr(qh, QH_fin, infile)
    set_ptr(qh, QH_fout, outfile)
    set_i32(qh, QH_furthest_id, qh_IDunknown)
    set_f64(qh, QH_JOGGLEmax, REALmax)
    set_f64(qh, QH_KEEPminArea, REALmax)
    set_f64(qh, QH_last_low, REALmax)
    set_f64(qh, QH_last_high, REALmax)
    set_f64(qh, QH_last_newhigh, REALmax)
    set_i32(qh, QH_last_random, 1)  # reentrant only
    set_f64(qh, QH_lastcpu, 0.0)
    set_f64(qh, QH_max_outside, 0.0)
    set_f64(qh, QH_max_vertex, 0.0)
    set_f64(qh, QH_MAXabs_coord, 0.0)
    set_f64(qh, QH_MAXsumcoord, 0.0)
    set_f64(qh, QH_MAXwidth, -REALmax)
    set_u32(qh, QH_MERGEindependent, 1)
    set_f64(qh, QH_MINdenom_1, fmax_(1.0 / REALmax, REALmin))  # used by qh_scalepoints
    set_f64(qh, QH_MINoutside, 0.0)
    set_f64(qh, QH_MINvisible, REALmax)
    set_f64(qh, QH_MAXcoplanar, REALmax)
    set_f64(qh, QH_outside_err, REALmax)
    set_f64(qh, QH_premerge_centrum, 0.0)
    set_f64(qh, QH_premerge_cos, REALmax)
    set_u32(qh, QH_PRINTprecision, 1)
    set_f64(qh, QH_PRINTradius, 0.0)
    set_f64(qh, QH_postmerge_cos, REALmax)
    set_f64(qh, QH_postmerge_centrum, 0.0)
    set_i32(qh, QH_ROTATErandom, INT_MIN)
    set_u32(qh, QH_MERGEvertices, 1)
    set_f64(qh, QH_totarea, 0.0)
    set_f64(qh, QH_totvol, 0.0)
    set_f64(qh, QH_TRACEdist, REALmax)
    set_i32(qh, QH_TRACEpoint, qh_IDnone)  # recompile to trace a point, or use 'TPn'
    set_u32(qh, QH_tracefacet_id, UINT_MAX)  # recompile to trace a facet
    set_u32(qh, QH_traceridge_id, UINT_MAX)  # recompile to trace a ridge
    set_u32(qh, QH_tracevertex_id, UINT_MAX)  # recompile to trace a vertex
    var timedata = Array[Int64, 1](fill=0)
    var seed = Int32(external_call["time", Int64](out_ptr(timedata)))
    srand(qh, seed)
    set_i32(qh, QH_run_id, rand(qh))
    if not i32(qh, QH_run_id):
        set_i32(qh, QH_run_id, i32(qh, QH_run_id) + 1)  # guarantee non-zero
    opt_i(qh, "run-id", QH_run_id)
    _ = external_call["strcat", UInt64](qh + UInt64(QH_qhull), cstr("qhull"))


def initthresholds(qh: UInt64, command: UInt64) raises QhullFailure:
    """qh_initthresholds: the thresholds for printing ('Pdn', 'PDn') and the bounds for scaling ('Qbk',
    'QBk', 'QbB') from command."""
    var s = command
    var lastwarning = UInt64(0)
    var maxdim = i32(qh, QH_input_dim)
    if u32(qh, QH_DELAUNAY) and (u32(qh, QH_PROJECTdelaunay) or i32(qh, QH_PROJECTinput)):
        maxdim += 1
    while ch(s):
        if ch(s) == c_("-"):
            s += 1
        if ch(s) == c_("P"):
            var lastoption = s
            s += 1
            while ch(s):
                var key = ch(s)
                s += 1
                if isspace(key):
                    break
                if key == c_("d") or key == c_("D"):
                    if not isdigit(ch(s)):
                        fprintf(qh, 7044, cptr(ferr(qh)), cformat("qhull option warning: no dimension given for Print option 'P%c' at: %s.  Ignored\n"), Int32(Int8(key)), cptr(s - 1))
                        lastwarning = lastoption
                        continue
                    var idx = strtol_s(s)
                    if idx >= i32(qh, QH_hull_dim):
                        fprintf(qh, 7045, cptr(ferr(qh)), cformat("qhull option warning: dimension %d for Print option 'P%c' is >= %d.  Ignored\n"), Int32(idx), Int32(Int8(key)), Int32(i32(qh, QH_hull_dim)))
                        lastwarning = lastoption
                        continue
                    var value: Float64
                    if ch(s) == c_(":"):
                        s += 1
                        value = strtod_s(s)
                        if fabs_(value) > 1.0:
                            fprintf(qh, 7046, cptr(ferr(qh)), cformat("qhull option warning: value %2.4g for Print option 'P%c' is > +1 or < -1.  Ignored\n"), Float64(value), Int32(Int8(key)))
                            lastwarning = lastoption
                            continue
                    else:
                        value = 0.0
                    if key == c_("d"):
                        store[Float64](real_at(ptr(qh, QH_lower_threshold), idx), value)
                    else:
                        store[Float64](real_at(ptr(qh, QH_upper_threshold), idx), value)
        elif ch(s) == c_("Q"):
            var lastoption = s
            s += 1
            while ch(s):
                var key = ch(s)
                s += 1
                if isspace(key):
                    break
                if key == c_("b") and ch(s) == c_("B"):
                    s += 1
                    var k = maxdim
                    while k:
                        k -= 1
                        store[Float64](real_at(ptr(qh, QH_lower_bound), k), -qh_DEFAULTbox)
                        store[Float64](real_at(ptr(qh, QH_upper_bound), k), qh_DEFAULTbox)
                elif key == c_("b") and ch(s) == c_("b"):
                    s += 1
                elif key == c_("b") or key == c_("B"):
                    if not isdigit(ch(s)):
                        fprintf(qh, 7047, cptr(ferr(qh)), cformat("qhull option warning: no dimension given for Qhull option 'Q%c'\n"), Int32(Int8(key)))
                        lastwarning = lastoption
                        continue
                    var idx = strtol_s(s)
                    if idx >= maxdim:
                        fprintf(qh, 7048, cptr(ferr(qh)), cformat("qhull option warning: dimension %d for Qhull option 'Q%c' is >= %d.  Ignored\n"), Int32(idx), Int32(Int8(key)), Int32(maxdim))
                        lastwarning = lastoption
                        continue
                    var value: Float64
                    if ch(s) == c_(":"):
                        s += 1
                        value = strtod_s(s)
                    elif key == c_("b"):
                        value = -qh_DEFAULTbox
                    else:
                        value = qh_DEFAULTbox
                    if key == c_("b"):
                        store[Float64](real_at(ptr(qh, QH_lower_bound), idx), value)
                    else:
                        store[Float64](real_at(ptr(qh, QH_upper_bound), idx), value)
        else:
            while ch(s) and not isspace(ch(s)):
                s += 1
        while isspace(ch(s)):
            s += 1
    var k = i32(qh, QH_hull_dim)
    while k:
        k -= 1
        if load[Float64](real_at(ptr(qh, QH_lower_threshold), k)) > -REALmax / 2:
            set_u32(qh, QH_GOODthreshold, 1)
            if load[Float64](real_at(ptr(qh, QH_upper_threshold), k)) < REALmax / 2:
                set_u32(qh, QH_SPLITthresholds, 1)
                set_u32(qh, QH_GOODthreshold, 0)
                break
        elif load[Float64](real_at(ptr(qh, QH_upper_threshold), k)) < REALmax / 2:
            set_u32(qh, QH_GOODthreshold, 1)
    if lastwarning and not u32(qh, QH_ALLOWwarning):
        fprintf(qh, 6036, cptr(ferr(qh)), cformat("qhull option error: see previous warnings, use 'Qw' to override: '%s' (last offset %d)\n"), cptr(command), Int32(truncate_offset(lastwarning - command)))
        errexit(qh, qh_ERRinput)


def lib_check(qhullLibraryType: Int32, qhTsize: Int32, vertexTsize: Int32, ridgeTsize: Int32, facetTsize: Int32,
              setTsize: Int32, qhmemTsize: Int32):
    """qh_lib_check: reports an error if the library does not agree with the caller (no qh_errexit)."""
    var last_errcode = qh_ERRnone
    if qhullLibraryType == QHULL_NON_REENTRANT:  # 0
        fprintf_stderr(6257, cptr(stderr_file()), cformat("qh_lib_check: Incorrect qhull library called.  Caller uses non-reentrant Qhull with a static qhT.  Qhull library is reentrant.\n"))
        last_errcode = 6257
    elif qhullLibraryType == QHULL_QH_POINTER:  # 1
        fprintf_stderr(6258, cptr(stderr_file()), cformat("qh_lib_check: Incorrect qhull library called.  Caller uses non-reentrant Qhull with a dynamic qhT via qh_QHpointer.  Qhull library is reentrant.\n"))
        last_errcode = 6258
    elif qhullLibraryType != QHULL_REENTRANT:  # 2
        fprintf_stderr(6262, cptr(stderr_file()), cformat("qh_lib_check: Expecting qhullLibraryType QHULL_NON_REENTRANT(0), QHULL_QH_POINTER(1), or QHULL_REENTRANT(2).  Got %d\n"), Int32(qhullLibraryType))
        last_errcode = 6262
    if qhTsize != Int32(QH_SIZE):
        fprintf_stderr(6249, cptr(stderr_file()), cformat("qh_lib_check: Incorrect qhull library called.  Size of qhT for caller is %d, but for qhull library is %d.\n"), Int32(qhTsize), Int32(QH_SIZE))
        last_errcode = 6249
    if vertexTsize != Int32(VERTEXT_SIZE):
        fprintf_stderr(6250, cptr(stderr_file()), cformat("qh_lib_check: Incorrect qhull library called.  Size of vertexT for caller is %d, but for qhull library is %d.\n"), Int32(vertexTsize), Int32(VERTEXT_SIZE))
        last_errcode = 6250
    if ridgeTsize != Int32(RIDGET_SIZE):
        fprintf_stderr(6251, cptr(stderr_file()), cformat("qh_lib_check: Incorrect qhull library called.  Size of ridgeT for caller is %d, but for qhull library is %d.\n"), Int32(ridgeTsize), Int32(RIDGET_SIZE))
        last_errcode = 6251
    if facetTsize != Int32(FACETT_SIZE):
        fprintf_stderr(6252, cptr(stderr_file()), cformat("qh_lib_check: Incorrect qhull library called.  Size of facetT for caller is %d, but for qhull library is %d.\n"), Int32(facetTsize), Int32(FACETT_SIZE))
        last_errcode = 6252
    if setTsize and setTsize != Int32(SETT_SIZE):
        fprintf_stderr(6253, cptr(stderr_file()), cformat("qh_lib_check: Incorrect qhull library called.  Size of setT for caller is %d, but for qhull library is %d.\n"), Int32(setTsize), Int32(SETT_SIZE))
        last_errcode = 6253
    if qhmemTsize and UInt64(Int(qhmemTsize)) != UInt64(QHMEM_SIZE):  # int compared with size_t
        fprintf_stderr(6254, cptr(stderr_file()), cformat("qh_lib_check: Incorrect qhull library called.  Size of qhmemT for caller is %d, but for qhull library is %d.\n"), Int32(qhmemTsize), Int32(QHMEM_SIZE))
        last_errcode = 6254
    if last_errcode:
        fprintf_stderr(6259, cptr(stderr_file()), cformat("qhull internal error (qh_lib_check): Cannot continue due to QH%d.  '%s' is not reentrant (e.g., qhull.so) or out-of-date.  Exit with %d\n"), Int32(last_errcode), cformat(VERSION2), Int32(last_errcode - 6200))
        qh_exit(last_errcode - 6200)  # can not use qh_errexit(), must be less than 255


def option(qh: UInt64, opt: UInt64, i: MaybeInt, r: MaybeReal) raises QhullFailure:
    """qh_option: appends an option description to qh.qhull_options (no qh_errexit except for a long
    option)."""
    var buf = Array[UInt8, OPTIONbufsize](fill=0)
    var bufp = UInt64(Int(buf.unsafe_ptr()))
    if UInt64(Int(strlen(opt))) > UInt64(OPTIONbufsize - 30 - 30):
        fprintf(qh, 6408, cptr(ferr(qh)), cformat("qhull internal error (qh_option): option (%d chars) has more than %d chars.  May overflow temporary buffer.  Option '%s'\n"), Int32(strlen(opt)), Int32(OPTIONbufsize - 30 - 30), cptr(opt))
        errexit(qh, qh_ERRqhull)
    var buflen: Int32 = 0
    buflen += external_call["snprintf", Int32, num_fixed_args=3](cptr(bufp), UInt64(OPTIONbufsize), cformat("  %s"), cptr(opt))
    if i:
        buflen += external_call["snprintf", Int32, num_fixed_args=3](cptr(bufp + UInt64(Int(buflen))),
                                                           UInt64(OPTIONbufsize) - UInt64(Int(buflen)), cformat(" %d"), i.value()[])
    if r:
        buflen += external_call["snprintf", Int32, num_fixed_args=3](cptr(bufp + UInt64(Int(buflen))),
                                                           UInt64(OPTIONbufsize) - UInt64(Int(buflen)), cformat(" %2.2g"), r.value()[])
    set_i32(qh, QH_qhull_optionlen, i32(qh, QH_qhull_optionlen) + buflen)
    var options = qh + UInt64(QH_qhull_options)
    var remainder = Int32(Int64(UInt64(QHULL_OPTIONSsize) - UInt64(Int(strlen(options))))) - 1
    if remainder < 0:
        remainder = 0
    if i32(qh, QH_qhull_optionlen) >= qh_OPTIONline and remainder > 0:
        _ = external_call["strncat", UInt64](options, cstr("\n"), UInt64(Int(remainder)))
        remainder -= 1
        set_i32(qh, QH_qhull_optionlen, buflen)
    if buflen > remainder:
        if tracing(qh, 1):
            fprintf_buffer(qh, ferr(qh), 1058, "qh_option: option would overflow qh.qhull_options. Truncated '%s'\n",
                           out_ptr(buf))
    _ = external_call["strncat", UInt64](options, bufp, UInt64(UInt32(remainder)))


def zero(qh: UInt64, errfile: UInt64) raises QhullFailure:
    """qh_zero: clears all of qhT and initializes qh.qhmem for qh_new_qhull."""
    _ = external_call["memset", UInt64](qh, Int32(0), UInt64(QH_SIZE))  # every field is 0, FALSE, NULL
    set_u32(qh, QH_NOerrexit, 1)
    mem_init(qh, errfile)

# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull's quick-fit allocation and memory counters (mem_r.c).

The reference configuration disables qh_TRACEshort and qh_NOmem.
"""
from cstdio import cptr, cformat, stderr_file
from qhull_errors import QhullFailure
from std.ffi import external_call
from raw import load, store
from qhull import *
from qhull_layout import QHMEM_SIZE, qh_ERRmem, qh_ERRqhull

comptime MSG_MEMALLOC_NEG = "qhull error (qh_memalloc): negative request size (%d).  Did int overflow due to high-D?\n"
comptime MSG_MEMALLOC_BUFFER = "qhull error (qh_memalloc): insufficient memory to allocate short memory buffer (%d bytes)\n"
comptime MSG_MEMALLOC_TOT = "qhull internal error (qh_memalloc): short totbuffer %d != totshort+totfree... %d\n"
comptime MSG_MEMALLOC_INIT = "qhull internal error (qh_memalloc): qhmem has not been initialized.\n"
comptime MSG_MEMALLOC_LONG = "qhull error (qh_memalloc): insufficient memory to allocate %d bytes\n"
comptime MSG_MEMALLOC_TRACE = "qh_mem %p n %8d alloc long: %d bytes (tot %d cnt %d)\n"
comptime MSG_MEMFREE_TRACE = "qh_mem %p n %8d free long: %d bytes (tot %d cnt %d)\n"


@inline(.always)
def int_at(table: UInt64, i: Int32) -> Int32:
    return load[Int32](table + UInt64(Int(i) * 4))


@inline(.always)
def set_int_at(table: UInt64, i: Int32, value: Int32):
    store[Int32](table + UInt64(Int(i) * 4), value)


def mem_alloc(qh: UInt64, insize: Int32) raises QhullFailure -> UInt64:
    """qh_memalloc(qh, insize): object of insize bytes (short: freelist or buffer; long: qh_malloc)."""
    var ferr = ptr(qh, QHMEM_FERR)
    if insize < 0:
        fprintf(qh, 6235, cptr(ferr), cformat(MSG_MEMALLOC_NEG), Int32(insize))
        errexit(qh, qh_ERRmem)

    if insize >= 0 and insize <= i32(qh, QHMEM_LASTSIZE):
        var idx = int_at(ptr(qh, QHMEM_INDEXTABLE), insize)
        var outsize = int_at(ptr(qh, QHMEM_SIZETABLE), idx)
        set_i32(qh, QHMEM_TOTSHORT, i32(qh, QHMEM_TOTSHORT) + outsize)
        var freelistp = ptr(qh, QHMEM_FREELISTS) + UInt64(Int(idx) * 8)
        var object = load[UInt64](freelistp)
        if object:
            # the freelist link is the object's first word (qh_memalloc_ pops it)
            set_i32(qh, QHMEM_CNTQUICK, i32(qh, QHMEM_CNTQUICK) + 1)
            set_i32(qh, QHMEM_TOTFREE, i32(qh, QHMEM_TOTFREE) - outsize)
            store[UInt64](freelistp, load[UInt64](object))
            return object

        set_i32(qh, QHMEM_CNTSHORT, i32(qh, QHMEM_CNTSHORT) + 1)
        if outsize > i32(qh, QHMEM_FREESIZE):
            set_i32(qh, QHMEM_TOTDROPPED, i32(qh, QHMEM_TOTDROPPED) + i32(qh, QHMEM_FREESIZE))
            var bufsize = i32(qh, QHMEM_BUFINIT) if not ptr(qh, QHMEM_CURBUFFER) else i32(qh, QHMEM_BUFSIZE)
            var newbuffer = qh_malloc(UInt64(Int(bufsize)))
            if not newbuffer:
                fprintf(qh, 6080, cptr(ferr), cformat(MSG_MEMALLOC_BUFFER), Int32(bufsize))
                errexit(qh, qh_ERRmem)
            # buffers are linked through their first word
            store[UInt64](newbuffer, ptr(qh, QHMEM_CURBUFFER))
            set_ptr(qh, QHMEM_CURBUFFER, newbuffer)
            var alignmask = i32(qh, QHMEM_ALIGNMASK)
            var size = (Int32(8) + alignmask) & ~alignmask
            set_ptr(qh, QHMEM_FREEMEM, newbuffer + UInt64(Int(size)))
            set_i32(qh, QHMEM_FREESIZE, bufsize - size)
            set_i32(qh, QHMEM_TOTBUFFER, i32(qh, QHMEM_TOTBUFFER) + bufsize - size)
            # periodically test totbuffer: it matches at beginning and exit of every call
            var n = (i32(qh, QHMEM_TOTSHORT) + i32(qh, QHMEM_TOTFREE) + i32(qh, QHMEM_TOTDROPPED)
                     + i32(qh, QHMEM_FREESIZE) - outsize)
            if i32(qh, QHMEM_TOTBUFFER) != n:
                fprintf(qh, 6212, cptr(ferr), cformat(MSG_MEMALLOC_TOT), Int32(i32(qh, QHMEM_TOTBUFFER)), Int32(n))
                errexit(qh, qh_ERRmem)

        object = ptr(qh, QHMEM_FREEMEM)
        set_ptr(qh, QHMEM_FREEMEM, object + UInt64(Int(outsize)))
        set_i32(qh, QHMEM_FREESIZE, i32(qh, QHMEM_FREESIZE) - outsize)
        set_i32(qh, QHMEM_TOTUNUSED, i32(qh, QHMEM_TOTUNUSED) + outsize - insize)
        return object

    # long allocation
    if not ptr(qh, QHMEM_INDEXTABLE):
        fprintf(qh, 6081, cptr(ferr), cformat(MSG_MEMALLOC_INIT))
        errexit(qh, qh_ERRqhull)
    var outsize = insize
    var object = qh_malloc(UInt64(Int(outsize)))
    if not object:
        fprintf(qh, 6082, cptr(ferr), cformat(MSG_MEMALLOC_LONG), Int32(outsize))
        errexit(qh, qh_ERRmem)
    set_i32(qh, QHMEM_CNTLONG, i32(qh, QHMEM_CNTLONG) + 1)
    set_i32(qh, QHMEM_TOTLONG, i32(qh, QHMEM_TOTLONG) + outsize)
    if i32(qh, QHMEM_MAXLONG) < i32(qh, QHMEM_TOTLONG):
        set_i32(qh, QHMEM_MAXLONG, i32(qh, QHMEM_TOTLONG))
    if i32(qh, QHMEM_ISTRACING) >= 5:
        fprintf(qh, 8057, cptr(ferr), cformat(MSG_MEMALLOC_TRACE), cptr(object), Int32(i32(qh, QHMEM_CNTLONG) + i32(qh, QHMEM_FREELONG)), Int32(outsize), Int32(i32(qh, QHMEM_TOTLONG)), Int32(i32(qh, QHMEM_CNTLONG) - i32(qh, QHMEM_FREELONG)))
    return object


def freelist_count(qh: UInt64, i: Int32) -> Int32:
    var count = Int32(0)
    var object = load[UInt64](ptr(qh, QHMEM_FREELISTS) + UInt64(Int(i) * 8))
    while object:
        count += 1
        object = load[UInt64](object)
    return count


def mem_check(qh: UInt64) raises QhullFailure:
    """qh_memcheck(qh): qhmem is initialized and totfree is the sum of the freelists."""
    if not qh:
        fprintf_stderr(6243, cptr(stderr_file()), cformat("qhull internal error (qh_memcheck): qh is 0.  It does not point to a qhT\n"))
        qh_exit(qh_ERRqhull)  # can not use qh_errexit()
    var ferr = ptr(qh, QHMEM_FERR)
    var tracing = i32(qh, QHMEM_ISTRACING)
    var alignmask = i32(qh, QHMEM_ALIGNMASK)
    if ferr == 0 or tracing < 0 or tracing > 10 or alignmask < 0 or ((alignmask + 1) & alignmask) != 0:
        fprintf_stderr(6244, cptr(stderr_file()), cformat("qhull internal error (qh_memcheck): either qh->qhmem is overwritten or qh->qhmem is not initialized.  Call qh_meminit or qh_new_qhull before calling qh_mem routines.  ferr %p, IsTracing %d, ALIGNmask 0x%x\n"), cptr(ferr), Int32(tracing), UInt32(alignmask))
        qh_exit(qh_ERRqhull)  # can not use qh_errexit()
    if tracing != 0:
        fprintf(qh, 8143, cptr(ferr), cformat("qh_memcheck: check size of freelists on qh->qhmem\nqh_memcheck: A segmentation fault indicates an overwrite of qh->qhmem\n"))
    var totfree = Int32(0)
    for i_ in range(Int(i32(qh, QHMEM_TABLESIZE))):
        var i = Int32(i_)
        totfree += int_at(ptr(qh, QHMEM_SIZETABLE), i) * freelist_count(qh, i)
    if totfree != i32(qh, QHMEM_TOTFREE):
        fprintf(qh, 6211, cptr(ferr), cformat("qhull internal error (qh_memcheck): totfree %d not equal to freelist total %d\n"), Int32(i32(qh, QHMEM_TOTFREE)), Int32(totfree))
        errexit(qh, qh_ERRqhull)
    if tracing != 0:
        fprintf(qh, 8144, cptr(ferr), cformat("qh_memcheck: total size of freelists totfree (%d) is the same as qh->qhmem.totfree\n"), Int32(totfree))


def mem_free(qh: UInt64, object: UInt64, insize: Int32) raises QhullFailure:
    """qh_memfree(qh, object, insize): short objects go on their freelist, long ones to qh_free."""
    if not object:
        return
    if insize <= i32(qh, QHMEM_LASTSIZE):
        set_i32(qh, QHMEM_FREESHORT, i32(qh, QHMEM_FREESHORT) + 1)
        var idx = int_at(ptr(qh, QHMEM_INDEXTABLE), insize)
        var outsize = int_at(ptr(qh, QHMEM_SIZETABLE), idx)
        set_i32(qh, QHMEM_TOTFREE, i32(qh, QHMEM_TOTFREE) + outsize)
        set_i32(qh, QHMEM_TOTSHORT, i32(qh, QHMEM_TOTSHORT) - outsize)
        var freelistp = ptr(qh, QHMEM_FREELISTS) + UInt64(Int(idx) * 8)
        store[UInt64](object, load[UInt64](freelistp))
        store[UInt64](freelistp, object)
    else:
        set_i32(qh, QHMEM_FREELONG, i32(qh, QHMEM_FREELONG) + 1)
        set_i32(qh, QHMEM_TOTLONG, i32(qh, QHMEM_TOTLONG) - insize)
        if i32(qh, QHMEM_ISTRACING) >= 5:
            fprintf(qh, 8058, cptr(ptr(qh, QHMEM_FERR)), cformat(MSG_MEMFREE_TRACE), cptr(object), Int32(i32(qh, QHMEM_CNTLONG) + i32(qh, QHMEM_FREELONG)), Int32(insize), Int32(i32(qh, QHMEM_TOTLONG)), Int32(i32(qh, QHMEM_CNTLONG) - i32(qh, QHMEM_FREELONG)))
        qh_free(object)


def mem_clear(qh: UInt64):
    """memset(&qh->qhmem, 0, sizeof(qh->qhmem))."""
    _ = external_call["memset", UInt64](qh + UInt64(QHMEM), Int32(0), UInt64(QHMEM_SIZE))


def mem_freeshort(qh: UInt64, curlong: IntOut, totlong: IntOut):
    """qh_memfreeshort(qh, curlong, totlong): frees all short memory and the qhmem tables."""
    curlong[] = i32(qh, QHMEM_CNTLONG) - i32(qh, QHMEM_FREELONG)
    totlong[] = i32(qh, QHMEM_TOTLONG)
    var buffer = ptr(qh, QHMEM_CURBUFFER)
    while buffer:
        var nextbuffer = load[UInt64](buffer)
        qh_free(buffer)
        buffer = nextbuffer
    set_ptr(qh, QHMEM_CURBUFFER, 0)
    var index_table = ptr(qh, QHMEM_INDEXTABLE)
    var freelists = ptr(qh, QHMEM_FREELISTS)
    var sizes = ptr(qh, QHMEM_SIZETABLE)
    if index_table:
        qh_free(index_table)
    if freelists:
        qh_free(freelists)
    if sizes:
        qh_free(sizes)
    var ferr = ptr(qh, QHMEM_FERR)
    mem_clear(qh)  # every field is 0, FALSE, NULL
    set_ptr(qh, QHMEM_FERR, ferr)


def mem_init(qh: UInt64, ferr: UInt64) raises QhullFailure:
    """Clear qhmem; the build verifies the supported 64-bit C layouts."""
    mem_clear(qh)
    if ferr:
        set_ptr(qh, QHMEM_FERR, ferr)
    else:
        set_ptr(qh, QHMEM_FERR, stderr_file())
    mem_check(qh)


def mem_initbuffers(qh: UInt64, tracelevel: Int32, alignment: Int32, numsizes: Int32, bufsize: Int32,
                    bufinit: Int32) raises QhullFailure:
    """qh_meminitbuffers(qh, tracelevel, alignment, numsizes, bufsize, bufinit)."""
    set_i32(qh, QHMEM_ISTRACING, tracelevel)
    set_i32(qh, QHMEM_NUMSIZES, numsizes)
    set_i32(qh, QHMEM_BUFSIZE, bufsize)
    set_i32(qh, QHMEM_BUFINIT, bufinit)
    var ferr = ptr(qh, QHMEM_FERR)
    if alignment <= 0 or (alignment & (alignment - 1)) != 0:
        fprintf(qh, 6085, cptr(ferr), cformat("qhull internal error (qh_meminit): memory alignment %d is not a power of 2\n"), Int32(alignment))
        errexit(qh, qh_ERRqhull)
    set_i32(qh, QHMEM_ALIGNMASK, alignment - 1)
    set_ptr(qh, QHMEM_SIZETABLE, external_call["calloc", UInt64](UInt64(Int(numsizes)), UInt64(4)))
    set_ptr(qh, QHMEM_FREELISTS, external_call["calloc", UInt64](UInt64(Int(numsizes)), UInt64(8)))
    if not ptr(qh, QHMEM_SIZETABLE) or not ptr(qh, QHMEM_FREELISTS):
        fprintf(qh, 6086, cptr(ferr), cformat("qhull error (qh_meminit): insufficient memory\n"))
        errexit(qh, qh_ERRmem)
    if i32(qh, QHMEM_ISTRACING) >= 1:
        fprintf(qh, 8059, cptr(ferr), cformat("qh_meminitbuffers: memory initialized with alignment %d\n"), Int32(alignment))


def sort_ints(table: UInt64, n: Int32):
    """qsort(table, n, sizeof(int), qh_intcompare): ascending ints (equal ints are indistinguishable)."""
    for k_ in range(1, Int(n)):
        var k = Int32(k_)
        var value = int_at(table, k)
        var j = k - 1
        while j >= 0 and int_at(table, j) > value:
            set_int_at(table, j + 1, int_at(table, j))
            j -= 1
        set_int_at(table, j + 1, value)


def mem_setup(qh: UInt64) raises QhullFailure:
    """qh_memsetup(qh): sorts the sizes and builds indextable after the qh_memsize calls."""
    var sizetable = ptr(qh, QHMEM_SIZETABLE)
    sort_ints(sizetable, i32(qh, QHMEM_TABLESIZE))
    var lastsize = int_at(sizetable, i32(qh, QHMEM_TABLESIZE) - 1)
    set_i32(qh, QHMEM_LASTSIZE, lastsize)
    var ferr = ptr(qh, QHMEM_FERR)
    if lastsize >= i32(qh, QHMEM_BUFSIZE) or lastsize >= i32(qh, QHMEM_BUFINIT):
        fprintf(qh, 6087, cptr(ferr), cformat("qhull error (qh_memsetup): largest mem size %d is >= buffer size %d or initial buffer size %d\n"), Int32(lastsize), Int32(i32(qh, QHMEM_BUFSIZE)), Int32(i32(qh, QHMEM_BUFINIT)))
        errexit(qh, qh_ERRmem)
    var indextable = qh_malloc(UInt64(Int(lastsize) + 1) * 4)
    set_ptr(qh, QHMEM_INDEXTABLE, indextable)
    if not indextable:
        fprintf(qh, 6088, cptr(ferr), cformat("qhull error (qh_memsetup): insufficient memory\n"))
        errexit(qh, qh_ERRmem)
    var k = lastsize + 1
    while k > 0:
        k -= 1
        set_int_at(indextable, k, k)
    var i = Int32(0)
    for k2_ in range(Int(lastsize) + 1):
        var k2 = Int32(k2_)
        if int_at(indextable, k2) <= int_at(sizetable, i):
            set_int_at(indextable, k2, i)
        else:
            i += 1
            set_int_at(indextable, k2, i)


def mem_size(qh: UInt64, insize: Int32) raises QhullFailure:
    """qh_memsize(qh, size): defines a freelist for this size."""
    var ferr = ptr(qh, QHMEM_FERR)
    if i32(qh, QHMEM_LASTSIZE):
        fprintf(qh, 6089, cptr(ferr), cformat("qhull internal error (qh_memsize): qh_memsize called after qh_memsetup\n"))
        errexit(qh, qh_ERRqhull)
    var alignmask = i32(qh, QHMEM_ALIGNMASK)
    var size = (insize + alignmask) & ~alignmask
    if i32(qh, QHMEM_ISTRACING) >= 3:
        fprintf(qh, 3078, cptr(ferr), cformat("qh_memsize: quick memory of %d bytes\n"), Int32(size))
    var sizetable = ptr(qh, QHMEM_SIZETABLE)
    var k = i32(qh, QHMEM_TABLESIZE)
    while k > 0:
        k -= 1
        if int_at(sizetable, k) == size:
            return
    var tablesize = i32(qh, QHMEM_TABLESIZE)
    if tablesize < i32(qh, QHMEM_NUMSIZES):
        set_int_at(sizetable, tablesize, size)
        set_i32(qh, QHMEM_TABLESIZE, tablesize + 1)
    else:
        fprintf(qh, 7060, cptr(ferr), cformat("qhull warning (qh_memsize): free list table has room for only %d sizes\n"), Int32(i32(qh, QHMEM_NUMSIZES)))


def mem_statistics(qh: UInt64, fp: UInt64) raises QhullFailure:
    """qh_memstatistics(qh, fp): prints the memory statistics after qh_memcheck."""
    mem_check(qh)
    fprintf(qh, 9278, cptr(fp), cformat("\nmemory statistics:\n%7d quick allocations\n%7d short allocations\n%7d long allocations\n%7d short frees\n%7d long frees\n%7d bytes of short memory in use\n%7d bytes of short memory in freelists\n%7d bytes of dropped short memory\n%7d bytes of unused short memory (estimated)\n%7d bytes of long memory allocated (max, except for input)\n%7d bytes of long memory in use (in %d pieces)\n%7d bytes of short memory buffers (minus links)\n%7d bytes per short memory buffer (initially %d bytes)\n"), Int32(i32(qh, QHMEM_CNTQUICK)), Int32(i32(qh, QHMEM_CNTSHORT)), Int32(i32(qh, QHMEM_CNTLONG)), Int32(i32(qh, QHMEM_FREESHORT)), Int32(i32(qh, QHMEM_FREELONG)), Int32(i32(qh, QHMEM_TOTSHORT)), Int32(i32(qh, QHMEM_TOTFREE)), Int32(i32(qh, QHMEM_TOTDROPPED) + i32(qh, QHMEM_FREESIZE)), Int32(i32(qh, QHMEM_TOTUNUSED)), Int32(i32(qh, QHMEM_MAXLONG)), Int32(i32(qh, QHMEM_TOTLONG)), Int32(i32(qh, QHMEM_CNTLONG) - i32(qh, QHMEM_FREELONG)), Int32(i32(qh, QHMEM_TOTBUFFER)), Int32(i32(qh, QHMEM_BUFSIZE)), Int32(i32(qh, QHMEM_BUFINIT)))
    var cntlarger = i32(qh, QHMEM_CNTLARGER)
    if cntlarger:
        fprintf(qh, 9279, cptr(fp), cformat("%7d calls to qh_setlarger\n%7.2g     average copy size\n"), Int32(cntlarger), Float64(Float64(i32(qh, QHMEM_TOTLARGER)) / Float64(cntlarger)))
        fprintf(qh, 9280, cptr(fp), cformat("  freelists(bytes->count):"))
    for i_ in range(Int(i32(qh, QHMEM_TABLESIZE))):
        var i = Int32(i_)
        fprintf(qh, 9281, cptr(fp), cformat(" %d->%d"), Int32(int_at(ptr(qh, QHMEM_SIZETABLE), i)), Int32(freelist_count(qh, i)))
    fprintf(qh, 9282, cptr(fp), cformat("\n\n"))


def mem_total(qh: UInt64, totlong: UInt64, curlong: UInt64, totshort: UInt64, curshort: UInt64,
              maxlong: UInt64, totbuffer: UInt64):
    """qh_memtotal(qh, ...): the long and short memory totals."""
    store[Int32](totlong, i32(qh, QHMEM_TOTLONG))
    store[Int32](curlong, i32(qh, QHMEM_CNTLONG) - i32(qh, QHMEM_FREELONG))
    store[Int32](totshort, i32(qh, QHMEM_TOTSHORT))
    store[Int32](curshort, i32(qh, QHMEM_CNTSHORT) + i32(qh, QHMEM_CNTQUICK) - i32(qh, QHMEM_FREESHORT))
    store[Int32](maxlong, i32(qh, QHMEM_MAXLONG))
    store[Int32](totbuffer, i32(qh, QHMEM_TOTBUFFER))


def mem_alloc_quick(qh: UInt64, insize: Int32) raises QhullFailure -> UInt64:
    """qh_memalloc_(qh, insize, ...): pops the freelist of a short size, else qh_memalloc."""
    var idx = int_at(ptr(qh, QHMEM_INDEXTABLE), insize)
    var freelistp = ptr(qh, QHMEM_FREELISTS) + UInt64(Int(idx) * 8)
    var object = load[UInt64](freelistp)
    if object:
        var outsize = int_at(ptr(qh, QHMEM_SIZETABLE), idx)
        set_i32(qh, QHMEM_TOTSHORT, i32(qh, QHMEM_TOTSHORT) + outsize)
        set_i32(qh, QHMEM_TOTFREE, i32(qh, QHMEM_TOTFREE) - outsize)
        set_i32(qh, QHMEM_CNTQUICK, i32(qh, QHMEM_CNTQUICK) + 1)
        store[UInt64](freelistp, load[UInt64](object))
        return object
    return mem_alloc(qh, insize)


def mem_free_quick(qh: UInt64, object: UInt64, insize: Int32):
    """qh_memfree_(qh, object, insize, ...): pushes a short object on its freelist."""
    if object:
        set_i32(qh, QHMEM_FREESHORT, i32(qh, QHMEM_FREESHORT) + 1)
        var idx = int_at(ptr(qh, QHMEM_INDEXTABLE), insize)
        var freelistp = ptr(qh, QHMEM_FREELISTS) + UInt64(Int(idx) * 8)
        var outsize = int_at(ptr(qh, QHMEM_SIZETABLE), idx)
        set_i32(qh, QHMEM_TOTSHORT, i32(qh, QHMEM_TOTSHORT) - outsize)
        set_i32(qh, QHMEM_TOTFREE, i32(qh, QHMEM_TOTFREE) + outsize)
        store[UInt64](object, load[UInt64](freelistp))
        store[UInt64](freelistp, object)

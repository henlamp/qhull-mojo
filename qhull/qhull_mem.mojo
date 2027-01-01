# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull's quick-fit allocation and memory counters (mem_r.c).

The reference configuration disables qh_TRACEshort and qh_NOmem.
"""
from cstdio import cformat, stderr_file
from qhull_errors import QhullFailure
from std.ffi import external_call
from qhull_layout import QHMEM_SIZE, qh_ERRmem, qh_ERRqhull
from refs import Ref
from structs import FreeObject, QhT
from qhull import errexit, fprintf, fprintf_stderr, qh_exit, qh_free, qh_malloc

comptime MSG_MEMALLOC_NEG = "qhull error (qh_memalloc): negative request size (%d).  Did int overflow due to high-D?\n"
comptime MSG_MEMALLOC_BUFFER = "qhull error (qh_memalloc): insufficient memory to allocate short memory buffer (%d bytes)\n"
comptime MSG_MEMALLOC_TOT = "qhull internal error (qh_memalloc): short totbuffer %d != totshort+totfree... %d\n"
comptime MSG_MEMALLOC_INIT = "qhull internal error (qh_memalloc): qhmem has not been initialized.\n"
comptime MSG_MEMALLOC_LONG = "qhull error (qh_memalloc): insufficient memory to allocate %d bytes\n"
comptime MSG_MEMALLOC_TRACE = "qh_mem %p n %8d alloc long: %d bytes (tot %d cnt %d)\n"
comptime MSG_MEMFREE_TRACE = "qh_mem %p n %8d free long: %d bytes (tot %d cnt %d)\n"


def mem_alloc[T: AnyType](qh: Ref[QhT], insize: Int32) raises QhullFailure -> Ref[T]:
    """qh_memalloc(qh, insize): object of insize bytes (short: freelist or buffer; long: qh_malloc)."""
    var ferr = qh[].qhmem.ferr
    if insize < 0:
        fprintf(qh, 6235, ferr.address, cformat(MSG_MEMALLOC_NEG), Int32(insize))
        errexit(qh, qh_ERRmem)

    if insize >= 0 and insize <= qh[].qhmem.LASTsize:
        var idx = qh[].qhmem.indextable[Int(insize)]
        var outsize = qh[].qhmem.sizetable[Int(idx)]
        qh[].qhmem.totshort = qh[].qhmem.totshort + outsize
        var freelistp = qh[].qhmem.freelists + Int(idx)
        var object = freelistp[]
        if object:
            # the freelist link is the object's first word (qh_memalloc_ pops it)
            qh[].qhmem.cntquick = qh[].qhmem.cntquick + 1
            qh[].qhmem.totfree = qh[].qhmem.totfree - outsize
            freelistp[] = object[].next
            return object.of[T]()

        qh[].qhmem.cntshort = qh[].qhmem.cntshort + 1
        if outsize > qh[].qhmem.freesize:
            qh[].qhmem.totdropped = qh[].qhmem.totdropped + qh[].qhmem.freesize
            var bufsize = qh[].qhmem.BUFinit if not qh[].qhmem.curbuffer else qh[].qhmem.BUFsize
            var newbuffer = qh_malloc[FreeObject](UInt64(Int(bufsize)))
            if not newbuffer:
                fprintf(qh, 6080, ferr.address, cformat(MSG_MEMALLOC_BUFFER), Int32(bufsize))
                errexit(qh, qh_ERRmem)
            # buffers are linked through their first word
            newbuffer[].next = qh[].qhmem.curbuffer
            qh[].qhmem.curbuffer = newbuffer
            var alignmask = qh[].qhmem.ALIGNmask
            var size = (Int32(8) + alignmask) & ~alignmask
            qh[].qhmem.freemem = newbuffer.of[UInt8]() + Int(size)
            qh[].qhmem.freesize = bufsize - size
            qh[].qhmem.totbuffer = qh[].qhmem.totbuffer + bufsize - size
            # periodically test totbuffer: it matches at beginning and exit of every call
            var n = (qh[].qhmem.totshort + qh[].qhmem.totfree + qh[].qhmem.totdropped
                     + qh[].qhmem.freesize - outsize)
            if qh[].qhmem.totbuffer != n:
                fprintf(qh, 6212, ferr.address, cformat(MSG_MEMALLOC_TOT), Int32(qh[].qhmem.totbuffer), Int32(n))
                errexit(qh, qh_ERRmem)

        var room = qh[].qhmem.freemem
        qh[].qhmem.freemem = room + Int(outsize)
        qh[].qhmem.freesize = qh[].qhmem.freesize - outsize
        qh[].qhmem.totunused = qh[].qhmem.totunused + outsize - insize
        return room.of[T]()

    # long allocation
    if not qh[].qhmem.indextable:
        fprintf(qh, 6081, ferr.address, cformat(MSG_MEMALLOC_INIT))
        errexit(qh, qh_ERRqhull)
    var outsize = insize
    var object = qh_malloc[T](UInt64(Int(outsize)))
    if not object:
        fprintf(qh, 6082, ferr.address, cformat(MSG_MEMALLOC_LONG), Int32(outsize))
        errexit(qh, qh_ERRmem)
    qh[].qhmem.cntlong = qh[].qhmem.cntlong + 1
    qh[].qhmem.totlong = qh[].qhmem.totlong + outsize
    if qh[].qhmem.maxlong < qh[].qhmem.totlong:
        qh[].qhmem.maxlong = qh[].qhmem.totlong
    if qh[].qhmem.IStracing >= 5:
        fprintf(qh, 8057, ferr.address, cformat(MSG_MEMALLOC_TRACE), object.address, Int32(qh[].qhmem.cntlong + qh[].qhmem.freelong), Int32(outsize), Int32(qh[].qhmem.totlong), Int32(qh[].qhmem.cntlong - qh[].qhmem.freelong))
    return object.of[T]()


def freelist_count(qh: Ref[QhT], i: Int32) -> Int32:
    var count = Int32(0)
    var object = qh[].qhmem.freelists[Int(i)]
    while object:
        count += 1
        object = object[].next
    return count


def mem_check(qh: Ref[QhT]) raises QhullFailure:
    """qh_memcheck(qh): qhmem is initialized and totfree is the sum of the freelists."""
    if not qh:
        fprintf_stderr(6243, stderr_file().address, cformat("qhull internal error (qh_memcheck): qh is 0.  It does not point to a qhT\n"))
        qh_exit(qh_ERRqhull)  # can not use qh_errexit()
    var ferr = qh[].qhmem.ferr
    var tracing = qh[].qhmem.IStracing
    var alignmask = qh[].qhmem.ALIGNmask
    if not ferr or tracing < 0 or tracing > 10 or alignmask < 0 or ((alignmask + 1) & alignmask) != 0:
        fprintf_stderr(6244, stderr_file().address, cformat("qhull internal error (qh_memcheck): either qh->qhmem is overwritten or qh->qhmem is not initialized.  Call qh_meminit or qh_new_qhull before calling qh_mem routines.  ferr %p, IsTracing %d, ALIGNmask 0x%x\n"), ferr.address, Int32(tracing), UInt32(alignmask))
        qh_exit(qh_ERRqhull)  # can not use qh_errexit()
    if tracing != 0:
        fprintf(qh, 8143, ferr.address, cformat("qh_memcheck: check size of freelists on qh->qhmem\nqh_memcheck: A segmentation fault indicates an overwrite of qh->qhmem\n"))
    var totfree = Int32(0)
    for i_ in range(Int(qh[].qhmem.TABLEsize)):
        var i = Int32(i_)
        totfree += qh[].qhmem.sizetable[Int(i)] * freelist_count(qh, i)
    if totfree != qh[].qhmem.totfree:
        fprintf(qh, 6211, ferr.address, cformat("qhull internal error (qh_memcheck): totfree %d not equal to freelist total %d\n"), Int32(qh[].qhmem.totfree), Int32(totfree))
        errexit(qh, qh_ERRqhull)
    if tracing != 0:
        fprintf(qh, 8144, ferr.address, cformat("qh_memcheck: total size of freelists totfree (%d) is the same as qh->qhmem.totfree\n"), Int32(totfree))


def mem_free[T: AnyType](qh: Ref[QhT], object: Ref[T], insize: Int32) raises QhullFailure:
    """qh_memfree(qh, object, insize): short objects go on their freelist, long ones to qh_free."""
    if not object:
        return
    if insize <= qh[].qhmem.LASTsize:
        qh[].qhmem.freeshort = qh[].qhmem.freeshort + 1
        var idx = qh[].qhmem.indextable[Int(insize)]
        var outsize = qh[].qhmem.sizetable[Int(idx)]
        qh[].qhmem.totfree = qh[].qhmem.totfree + outsize
        qh[].qhmem.totshort = qh[].qhmem.totshort - outsize
        var freelistp = qh[].qhmem.freelists + Int(idx)
        var free = object.of[FreeObject]()
        free[].next = freelistp[]
        freelistp[] = free
    else:
        qh[].qhmem.freelong = qh[].qhmem.freelong + 1
        qh[].qhmem.totlong = qh[].qhmem.totlong - insize
        if qh[].qhmem.IStracing >= 5:
            fprintf(qh, 8058, qh[].qhmem.ferr.address, cformat(MSG_MEMFREE_TRACE), object.address, Int32(qh[].qhmem.cntlong + qh[].qhmem.freelong), Int32(insize), Int32(qh[].qhmem.totlong), Int32(qh[].qhmem.cntlong - qh[].qhmem.freelong))
        qh_free(object)


def mem_clear(qh: Ref[QhT]):
    """memset(&qh->qhmem, 0, sizeof(qh->qhmem))."""
    _ = external_call["memset", UInt64](Ref(to=qh[].qhmem), Int32(0), UInt64(QHMEM_SIZE))


def mem_freeshort(qh: Ref[QhT], mut curlong: Int32, mut totlong: Int32):
    """qh_memfreeshort(qh, curlong, totlong): frees all short memory and the qhmem tables."""
    curlong = qh[].qhmem.cntlong - qh[].qhmem.freelong
    totlong = qh[].qhmem.totlong
    var buffer = qh[].qhmem.curbuffer
    while buffer:
        var nextbuffer = buffer[].next
        qh_free(buffer)
        buffer = nextbuffer
    qh[].qhmem.curbuffer = None
    var index_table = qh[].qhmem.indextable
    var freelists = qh[].qhmem.freelists
    var sizes = qh[].qhmem.sizetable
    if index_table:
        qh_free(index_table)
    if freelists:
        qh_free(freelists)
    if sizes:
        qh_free(sizes)
    var ferr = qh[].qhmem.ferr
    mem_clear(qh)  # every field is 0, FALSE, NULL
    qh[].qhmem.ferr = ferr


def mem_init(qh: Ref[QhT], ferr: Ref[NoneType]) raises QhullFailure:
    """Clear qhmem; the build verifies the supported 64-bit C layouts."""
    mem_clear(qh)
    if ferr:
        qh[].qhmem.ferr = ferr
    else:
        qh[].qhmem.ferr = stderr_file()
    mem_check(qh)


def mem_initbuffers(qh: Ref[QhT], tracelevel: Int32, alignment: Int32, numsizes: Int32, bufsize: Int32,
                    bufinit: Int32) raises QhullFailure:
    """qh_meminitbuffers(qh, tracelevel, alignment, numsizes, bufsize, bufinit)."""
    qh[].qhmem.IStracing = tracelevel
    qh[].qhmem.NUMsizes = numsizes
    qh[].qhmem.BUFsize = bufsize
    qh[].qhmem.BUFinit = bufinit
    var ferr = qh[].qhmem.ferr
    if alignment <= 0 or (alignment & (alignment - 1)) != 0:
        fprintf(qh, 6085, ferr.address, cformat("qhull internal error (qh_meminit): memory alignment %d is not a power of 2\n"), Int32(alignment))
        errexit(qh, qh_ERRqhull)
    qh[].qhmem.ALIGNmask = alignment - 1
    qh[].qhmem.sizetable = external_call["calloc", Ref[Int32]](UInt64(Int(numsizes)), UInt64(4))
    qh[].qhmem.freelists = external_call["calloc", Ref[Ref[FreeObject]]](UInt64(Int(numsizes)), UInt64(8))
    if not qh[].qhmem.sizetable or not qh[].qhmem.freelists:
        fprintf(qh, 6086, ferr.address, cformat("qhull error (qh_meminit): insufficient memory\n"))
        errexit(qh, qh_ERRmem)
    if qh[].qhmem.IStracing >= 1:
        fprintf(qh, 8059, ferr.address, cformat("qh_meminitbuffers: memory initialized with alignment %d\n"), Int32(alignment))


def sort_ints(table: Ref[Int32], n: Int32):
    """qsort(table, n, sizeof(int), qh_intcompare): ascending ints (equal ints are indistinguishable)."""
    for k_ in range(1, Int(n)):
        var k = Int32(k_)
        var value = table[Int(k)]
        var j = k - 1
        while j >= 0 and table[Int(j)] > value:
            table[Int(j + 1)] = table[Int(j)]
            j -= 1
        table[Int(j + 1)] = value


def mem_setup(qh: Ref[QhT]) raises QhullFailure:
    """qh_memsetup(qh): sorts the sizes and builds indextable after the qh_memsize calls."""
    var sizetable = qh[].qhmem.sizetable
    sort_ints(sizetable, qh[].qhmem.TABLEsize)
    var lastsize = sizetable[Int(qh[].qhmem.TABLEsize - 1)]
    qh[].qhmem.LASTsize = lastsize
    var ferr = qh[].qhmem.ferr
    if lastsize >= qh[].qhmem.BUFsize or lastsize >= qh[].qhmem.BUFinit:
        fprintf(qh, 6087, ferr.address, cformat("qhull error (qh_memsetup): largest mem size %d is >= buffer size %d or initial buffer size %d\n"), Int32(lastsize), Int32(qh[].qhmem.BUFsize), Int32(qh[].qhmem.BUFinit))
        errexit(qh, qh_ERRmem)
    var indextable = qh_malloc[Int32](UInt64(Int(lastsize) + 1) * 4)
    qh[].qhmem.indextable = indextable
    if not indextable:
        fprintf(qh, 6088, ferr.address, cformat("qhull error (qh_memsetup): insufficient memory\n"))
        errexit(qh, qh_ERRmem)
    var k = lastsize + 1
    while k > 0:
        k -= 1
        indextable[Int(k)] = k
    var i = Int32(0)
    for k2_ in range(Int(lastsize) + 1):
        var k2 = Int32(k2_)
        if indextable[Int(k2)] <= sizetable[Int(i)]:
            indextable[Int(k2)] = i
        else:
            i += 1
            indextable[Int(k2)] = i


def mem_size(qh: Ref[QhT], insize: Int32) raises QhullFailure:
    """qh_memsize(qh, size): defines a freelist for this size."""
    var ferr = qh[].qhmem.ferr
    if qh[].qhmem.LASTsize:
        fprintf(qh, 6089, ferr.address, cformat("qhull internal error (qh_memsize): qh_memsize called after qh_memsetup\n"))
        errexit(qh, qh_ERRqhull)
    var alignmask = qh[].qhmem.ALIGNmask
    var size = (insize + alignmask) & ~alignmask
    if qh[].qhmem.IStracing >= 3:
        fprintf(qh, 3078, ferr.address, cformat("qh_memsize: quick memory of %d bytes\n"), Int32(size))
    var sizetable = qh[].qhmem.sizetable
    var k = qh[].qhmem.TABLEsize
    while k > 0:
        k -= 1
        if sizetable[Int(k)] == size:
            return
    var tablesize = qh[].qhmem.TABLEsize
    if tablesize < qh[].qhmem.NUMsizes:
        sizetable[Int(tablesize)] = size
        qh[].qhmem.TABLEsize = tablesize + 1
    else:
        fprintf(qh, 7060, ferr.address, cformat("qhull warning (qh_memsize): free list table has room for only %d sizes\n"), Int32(qh[].qhmem.NUMsizes))


def mem_statistics(qh: Ref[QhT], fp: Ref[NoneType]) raises QhullFailure:
    """qh_memstatistics(qh, fp): prints the memory statistics after qh_memcheck."""
    mem_check(qh)
    fprintf(qh, 9278, fp.address, cformat("\nmemory statistics:\n%7d quick allocations\n%7d short allocations\n%7d long allocations\n%7d short frees\n%7d long frees\n%7d bytes of short memory in use\n%7d bytes of short memory in freelists\n%7d bytes of dropped short memory\n%7d bytes of unused short memory (estimated)\n%7d bytes of long memory allocated (max, except for input)\n%7d bytes of long memory in use (in %d pieces)\n%7d bytes of short memory buffers (minus links)\n%7d bytes per short memory buffer (initially %d bytes)\n"), Int32(qh[].qhmem.cntquick), Int32(qh[].qhmem.cntshort), Int32(qh[].qhmem.cntlong), Int32(qh[].qhmem.freeshort), Int32(qh[].qhmem.freelong), Int32(qh[].qhmem.totshort), Int32(qh[].qhmem.totfree), Int32(qh[].qhmem.totdropped + qh[].qhmem.freesize), Int32(qh[].qhmem.totunused), Int32(qh[].qhmem.maxlong), Int32(qh[].qhmem.totlong), Int32(qh[].qhmem.cntlong - qh[].qhmem.freelong), Int32(qh[].qhmem.totbuffer), Int32(qh[].qhmem.BUFsize), Int32(qh[].qhmem.BUFinit))
    var cntlarger = qh[].qhmem.cntlarger
    if cntlarger:
        fprintf(qh, 9279, fp.address, cformat("%7d calls to qh_setlarger\n%7.2g     average copy size\n"), Int32(cntlarger), Float64(Float64(qh[].qhmem.totlarger) / Float64(cntlarger)))
        fprintf(qh, 9280, fp.address, cformat("  freelists(bytes->count):"))
    for i_ in range(Int(qh[].qhmem.TABLEsize)):
        var i = Int32(i_)
        fprintf(qh, 9281, fp.address, cformat(" %d->%d"), Int32(qh[].qhmem.sizetable[Int(i)]), Int32(freelist_count(qh, i)))
    fprintf(qh, 9282, fp.address, cformat("\n\n"))


def mem_total(qh: Ref[QhT], totlong: Ref[Int32], curlong: Ref[Int32], totshort: Ref[Int32], curshort: Ref[Int32],
              maxlong: Ref[Int32], totbuffer: Ref[Int32]):
    """qh_memtotal(qh, ...): the long and short memory totals."""
    totlong[] = qh[].qhmem.totlong
    curlong[] = qh[].qhmem.cntlong - qh[].qhmem.freelong
    totshort[] = qh[].qhmem.totshort
    curshort[] = qh[].qhmem.cntshort + qh[].qhmem.cntquick - qh[].qhmem.freeshort
    maxlong[] = qh[].qhmem.maxlong
    totbuffer[] = qh[].qhmem.totbuffer


def mem_alloc_quick[T: AnyType](qh: Ref[QhT], insize: Int32) raises QhullFailure -> Ref[T]:
    """qh_memalloc_(qh, insize, ...): pops the freelist of a short size, else qh_memalloc."""
    var idx = qh[].qhmem.indextable[Int(insize)]
    var freelistp = qh[].qhmem.freelists + Int(idx)
    var object = freelistp[]
    if object:
        var outsize = qh[].qhmem.sizetable[Int(idx)]
        qh[].qhmem.totshort = qh[].qhmem.totshort + outsize
        qh[].qhmem.totfree = qh[].qhmem.totfree - outsize
        qh[].qhmem.cntquick = qh[].qhmem.cntquick + 1
        freelistp[] = object[].next
        return object.of[T]()
    return mem_alloc[T](qh, insize)


def mem_free_quick[T: AnyType](qh: Ref[QhT], object: Ref[T], insize: Int32):
    """qh_memfree_(qh, object, insize, ...): pushes a short object on its freelist."""
    if object:
        qh[].qhmem.freeshort = qh[].qhmem.freeshort + 1
        var idx = qh[].qhmem.indextable[Int(insize)]
        var freelistp = qh[].qhmem.freelists + Int(idx)
        var outsize = qh[].qhmem.sizetable[Int(idx)]
        qh[].qhmem.totshort = qh[].qhmem.totshort - outsize
        qh[].qhmem.totfree = qh[].qhmem.totfree + outsize
        var free = object.of[FreeObject]()
        free[].next = freelistp[]
        freelistp[] = free

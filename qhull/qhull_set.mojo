# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull's ABI-compatible sets (qset_r.c).

A setT is { int maxsize; setelemT e[maxsize + 1]; } with 8-byte elements (a
union of void *p and int i): the elements, a NULL terminator, and in
e[maxsize].i the actual size + 1 (0 when the set is full). As in the C, the
size slot is read and written as a 4-byte int and the elements as 8-byte
pointers. A set argument is the set's address, a setp argument the address of
the variable that holds it.
"""
from cstdio import cptr, cformat
from qhull_errors import QhullFailure
from std.collections import Array
from std.ffi import external_call
from raw import load, store
from qhull import *
from qhull_layout import SET_SIZE, SETelemsize, qh_ERRqhull
from qhull_mem import mem_alloc, mem_free, mem_alloc_quick, mem_free_quick

comptime SETT_SIZE: Int32 = Int32(SET_SIZE)
comptime SETELEM_SIZE: Int32 = SETelemsize


# --- the qset_r.h macros ---

@inline(.always)
def maxsize(set: UInt64) -> Int32:
    return load[Int32](set)


@inline(.always)
def elem_addr(set: UInt64, n: Int32) -> UInt64:
    """SETelemaddr_(set, n): &set->e[n].p."""
    return set + 8 + UInt64(Int(n) * 8)


@inline(.always)
def elem(set: UInt64, n: Int32) -> UInt64:
    """SETelem_(set, n)."""
    return load[UInt64](elem_addr(set, n))


@inline(.always)
def size_addr(set: UInt64) -> UInt64:
    """SETsizeaddr_(set): &set->e[set->maxsize]."""
    return elem_addr(set, maxsize(set))


@inline(.always)
def return_size(set: UInt64) -> Int32:
    """SETreturnsize_(set, size)."""
    var size = load[Int32](size_addr(set))
    return size - 1 if size else maxsize(set)


def error_exit_set(qh: UInt64, set: UInt64) raises QhullFailure:
    """qh_setprint(qh, qh->qhmem.ferr, "", set); qh_errexit(qh, qhmem_ERRqhull, NULL, NULL)."""
    set_print(qh, ptr(qh, QHMEM_FERR), cstr(""), set)
    errexit(qh, qh_ERRqhull)


def larger_if_full(qh: UInt64, setp_out: SetOut) raises QhullFailure -> UInt64:
    """if (!*setp || SETsizeaddr_(*setp)->i == 0) qh_setlarger(qh, setp); returns *setp."""
    var setp = out_addr(setp_out)
    var set = load[UInt64](setp)
    if not set or load[Int32](size_addr(set)) == 0:
        set_larger(qh, out_at[UInt64](setp))
        set = load[UInt64](setp)
    return set


# --- qset_r.c ---

def set_addnth(qh: UInt64, setp_out: SetOut, nth: Int32, newelem: UInt64) raises QhullFailure:
    """qh_setaddnth: inserts newelem at nth, shifting the later elements up."""
    var setp = out_addr(setp_out)
    var set = larger_if_full(qh, out_at[UInt64](setp))
    var sizep = size_addr(set)
    var oldsize = load[Int32](sizep) - 1
    if nth < 0 or nth > oldsize:
        fprintf(qh, 6171, cptr(ptr(qh, QHMEM_FERR)), cformat("qhull internal error (qh_setaddnth): nth %d is out-of-bounds for set:\n"), Int32(nth))
        error_exit_set(qh, set)
    store[Int32](sizep, load[Int32](sizep) + 1)
    var oldp = elem_addr(set, oldsize)
    var newp = oldp + 8
    var i = oldsize - nth + 1
    while i > 0:
        i -= 1
        store[UInt64](newp, load[UInt64](oldp))
        newp -= 8
        oldp -= 8
    store[UInt64](newp, newelem)


def set_addsorted(qh: UInt64, setp_out: SetOut, newelem: UInt64) raises QhullFailure:
    """qh_setaddsorted: adds newelem to a set sorted by address, unless it is already there."""
    var setp = out_addr(setp_out)
    var newindex = Int32(0)
    var set = load[UInt64](setp)
    if set:
        var elemp = elem_addr(set, 0)
        while True:
            var e = load[UInt64](elemp)
            elemp += 8
            if not e:
                break
            if e < newelem:
                newindex += 1
            elif e == newelem:
                return
            else:
                break
    set_addnth(qh, out_at[UInt64](setp), newindex, newelem)


def set_append(qh: UInt64, setp_out: SetOut, newelem: UInt64) raises QhullFailure:
    """qh_setappend: appends newelem (a NULL newelem is ignored)."""
    var setp = out_addr(setp_out)
    if not newelem:
        return
    var set = larger_if_full(qh, out_at[UInt64](setp))
    var sizep = size_addr(set)
    var count = load[Int32](sizep)
    store[Int32](sizep, count + 1)
    count -= 1
    var endp = elem_addr(set, count)
    store[UInt64](endp, newelem)
    store[UInt64](endp + 8, 0)


def set_append_set(qh: UInt64, setp_out: SetOut, set_a: UInt64) raises QhullFailure:
    """qh_setappend_set: appends the elements of set_a."""
    var setp = out_addr(setp_out)
    if not set_a:
        return
    var size_a = return_size(set_a)
    if not load[UInt64](setp):
        store[UInt64](setp, set_new(qh, size_a))
    var set = load[UInt64](setp)
    var sizep = size_addr(set)
    var size = load[Int32](sizep)
    if not size:
        size = maxsize(set)
    else:
        size -= 1
    if size + size_a > maxsize(set):
        var oldset = Array[UInt64, 1](fill=set)
        store[UInt64](setp, set_copy(qh, set, size_a))
        set_free(qh, out_ptr(oldset))
        set = load[UInt64](setp)
        sizep = size_addr(set)
    if size_a > 0:
        store[Int32](sizep, size + size_a + 1)
        _ = external_call["memcpy", UInt64](elem_addr(set, size), elem_addr(set_a, 0),
                                            UInt64(Int(size_a + 1) * 8))


def set_append2ndlast(qh: UInt64, setp_out: SetOut, newelem: UInt64) raises QhullFailure:
    """qh_setappend2ndlast: makes newelem the next-to-last element."""
    var setp = out_addr(setp_out)
    var set = larger_if_full(qh, out_at[UInt64](setp))
    var sizep = size_addr(set)
    var count = load[Int32](sizep)
    store[Int32](sizep, count + 1)
    count -= 1
    var endp = elem_addr(set, count)
    var lastp = endp - 8
    store[UInt64](endp, load[UInt64](lastp))
    store[UInt64](endp + 8, 0)
    store[UInt64](lastp, newelem)


def set_check(qh: UInt64, set: UInt64, tname: UInt64, id: UInt32) raises QhullFailure:
    """qh_setcheck: size within maxsize and NULL terminated."""
    if not set:
        return
    var size = return_size(set)
    var maxs = maxsize(set)
    var waserr = False
    var ferr = ptr(qh, QHMEM_FERR)
    if size > maxs or not maxs:
        fprintf(qh, 6172, cptr(ferr), cformat("qhull internal error (qh_setcheck): actual size %d of %s%d is greater than max size %d\n"), Int32(size), cptr(tname), Int32(id), Int32(maxs))
        waserr = True
    elif elem(set, size):
        fprintf(qh, 6173, cptr(ferr), cformat("qhull internal error (qh_setcheck): %s%d(size %d max %d) is not null terminated.\n"), cptr(tname), Int32(id), Int32(size - 1), Int32(maxs))
        waserr = True
    if waserr:
        set_print(qh, ferr, cstr("ERRONEOUS"), set)
        errexit(qh, qh_ERRqhull)


def set_compact(qh: UInt64, set: UInt64) raises QhullFailure:
    """qh_setcompact: removes the NULL elements."""
    if not set:
        return
    var size = return_size(set)
    var firstp = elem_addr(set, 0)
    var destp = firstp
    var elemp = firstp
    var endp = destp + UInt64(Int(size) * 8)
    while True:
        var e = load[UInt64](elemp)
        elemp += 8
        store[UInt64](destp, e)
        destp += 8
        if not e:
            destp -= 8
            if elemp > endp:
                break
    set_truncate(qh, set, Int32(Int(destp - firstp) // 8))


def set_copy(qh: UInt64, set: UInt64, extra: Int32) raises QhullFailure -> UInt64:
    """qh_setcopy: a copy of set with room for extra more elements."""
    var more = extra if extra >= 0 else Int32(0)
    var size = return_size(set)
    var newset = set_new(qh, size + more)
    store[Int32](size_addr(newset), size + 1)
    _ = external_call["memcpy", UInt64](elem_addr(newset, 0), elem_addr(set, 0), UInt64(Int(size + 1) * 8))
    return newset


@inline(.always)
def decrement_size(set: UInt64, sizep: UInt64):
    """if ((sizep->i--) == 0) sizep->i= set->maxsize;  (a full set has size maxsize)."""
    var i = load[Int32](sizep)
    store[Int32](sizep, i - 1)
    if i == 0:
        store[Int32](sizep, maxsize(set))


def set_del(set: UInt64, oldelem: UInt64) -> UInt64:
    """qh_setdel: deletes oldelem from an unsorted set (the last element takes its place)."""
    if not set:
        return 0
    var elemp = elem_addr(set, 0)
    while load[UInt64](elemp) != oldelem and load[UInt64](elemp):
        elemp += 8
    if load[UInt64](elemp):
        var sizep = size_addr(set)
        decrement_size(set, sizep)
        var lastp = elem_addr(set, load[Int32](sizep) - 1)
        store[UInt64](elemp, load[UInt64](lastp))
        store[UInt64](lastp, 0)
        return oldelem
    return 0


def set_dellast(set: UInt64) -> UInt64:
    """qh_setdellast: deletes and returns the last element."""
    if not set or not elem(set, 0):
        return 0
    var sizep = size_addr(set)
    var setsize = load[Int32](sizep)
    var returnvalue: UInt64
    if setsize:
        returnvalue = elem(set, setsize - 2)
        store[UInt64](elem_addr(set, setsize - 2), 0)
        store[Int32](sizep, load[Int32](sizep) - 1)
    else:
        var maxs = maxsize(set)
        returnvalue = elem(set, maxs - 1)
        store[UInt64](elem_addr(set, maxs - 1), 0)
        store[Int32](sizep, maxs)
    return returnvalue


def set_delnth(qh: UInt64, set: UInt64, nth: Int32) raises QhullFailure -> UInt64:
    """qh_setdelnth: deletes the nth element of an unsorted set."""
    var sizep = size_addr(set)
    decrement_size(set, sizep)
    var size = load[Int32](sizep)
    if nth < 0 or nth >= size:
        fprintf(qh, 6174, cptr(ptr(qh, QHMEM_FERR)), cformat("qhull internal error (qh_setdelnth): nth %d is out-of-bounds for set:\n"), Int32(nth))
        error_exit_set(qh, set)
    var elemp = elem_addr(set, nth)
    var lastp = elem_addr(set, load[Int32](sizep) - 1)
    var e = load[UInt64](elemp)
    store[UInt64](elemp, load[UInt64](lastp))
    store[UInt64](lastp, 0)
    return e


@inline(.always)
def shift_down(newp_start: UInt64):
    """while (((newp++)->p= (oldp++)->p)) ;  with oldp= newp+1."""
    var newp = newp_start
    var oldp = newp + 8
    while True:
        var e = load[UInt64](oldp)
        store[UInt64](newp, e)
        newp += 8
        oldp += 8
        if not e:
            break


def set_delnthsorted(qh: UInt64, set: UInt64, nth: Int32) raises QhullFailure -> UInt64:
    """qh_setdelnthsorted: deletes the nth element of a sorted set."""
    var sizep = size_addr(set)
    var i = load[Int32](sizep)
    if nth < 0 or (i and nth >= i - 1) or nth >= maxsize(set):
        fprintf(qh, 6175, cptr(ptr(qh, QHMEM_FERR)), cformat("qhull internal error (qh_setdelnthsorted): nth %d is out-of-bounds for set:\n"), Int32(nth))
        error_exit_set(qh, set)
    var newp = elem_addr(set, nth)
    var e = load[UInt64](newp)
    shift_down(newp)
    decrement_size(set, sizep)
    return e


def set_delsorted(set: UInt64, oldelem: UInt64) -> UInt64:
    """qh_setdelsorted: deletes oldelem from a sorted set."""
    if not set:
        return 0
    var newp = elem_addr(set, 0)
    while load[UInt64](newp) != oldelem and load[UInt64](newp):
        newp += 8
    if load[UInt64](newp):
        shift_down(newp)
        decrement_size(set, size_addr(set))
        return oldelem
    return 0


def set_duplicate(qh: UInt64, set: UInt64, elemsize: Int32) raises QhullFailure -> UInt64:
    """qh_setduplicate: a new set of copies of the elements (elemsize bytes each)."""
    var size = set_size(qh, set)
    if not size:
        return 0
    var new_set = Array[UInt64, 1](fill=set_new(qh, size))
    if set:
        var elemp = elem_addr(set, 0)
        while True:
            var e = load[UInt64](elemp)
            elemp += 8
            if not e:
                break
            var new_elem = mem_alloc(qh, elemsize)
            _ = external_call["memcpy", UInt64](new_elem, e, UInt64(Int(elemsize)))
            set_append(qh, out_ptr(new_set), new_elem)
    return new_set[0]


def set_endpointer(set: UInt64) -> UInt64:
    """qh_setendpointer: address of the NULL terminator."""
    var sizep = size_addr(set)
    var n = load[Int32](sizep)
    return elem_addr(set, n - 1) if n else sizep


def set_equal(set_a: UInt64, set_b: UInt64) -> Int32:
    """qh_setequal: same elements in the same order."""
    var size_a = Int32(0)
    var size_b = Int32(0)
    if set_a:
        size_a = return_size(set_a)
    if set_b:
        size_b = return_size(set_b)
    if size_a != size_b:
        return 0
    if not size_a:
        return 1
    if not external_call["memcmp", Int32](elem_addr(set_a, 0), elem_addr(set_b, 0), UInt64(Int(size_a) * 8)):
        return 1
    return 0


def set_equal_except(set_a: UInt64, skipelem_a: UInt64, set_b: UInt64, skipelem_b_in: UInt64) -> Int32:
    """qh_setequal_except: equal except for one element each (skipelem_b may be found)."""
    var skipelem_b = skipelem_b_in
    var elem_a = elem_addr(set_a, 0)
    var elem_b = elem_addr(set_b, 0)
    var skip = 0
    while True:
        if load[UInt64](elem_a) == skipelem_a:
            skip += 1
            elem_a += 8
        if skipelem_b:
            if load[UInt64](elem_b) == skipelem_b:
                skip += 1
                elem_b += 8
        elif load[UInt64](elem_a) != load[UInt64](elem_b):
            skip += 1
            skipelem_b = load[UInt64](elem_b)
            elem_b += 8
            if not skipelem_b:
                return 0
        if not load[UInt64](elem_a):
            break
        var a = load[UInt64](elem_a)
        elem_a += 8
        var b = load[UInt64](elem_b)
        elem_b += 8
        if a != b:
            return 0
    if skip != 2 or load[UInt64](elem_b):
        return 0
    return 1


def set_equal_skip(set_a: UInt64, skip_a: Int32, set_b: UInt64, skip_b: Int32) -> Int32:
    """qh_setequal_skip: equal except for element skip_a of set_a and skip_b of set_b."""
    var elem_a = elem_addr(set_a, 0)
    var elem_b = elem_addr(set_b, 0)
    var skip_ap = elem_addr(set_a, skip_a)
    var skip_bp = elem_addr(set_b, skip_b)
    while True:
        if elem_a == skip_ap:
            elem_a += 8
        if elem_b == skip_bp:
            elem_b += 8
        if not load[UInt64](elem_a):
            break
        var a = load[UInt64](elem_a)
        elem_a += 8
        var b = load[UInt64](elem_b)
        elem_b += 8
        if a != b:
            return 0
    if load[UInt64](elem_b):
        return 0
    return 1


@inline(.always)
def set_bytes(set: UInt64) -> Int32:
    """(int)sizeof(setT) + set->maxsize * SETelemsize."""
    return SETT_SIZE + maxsize(set) * SETELEM_SIZE


def set_free(qh: UInt64, setp_out: SetOut) raises QhullFailure:
    """qh_setfree: frees *setp and sets it to NULL."""
    var setp = out_addr(setp_out)
    var set = load[UInt64](setp)
    if set:
        var size = set_bytes(set)
        if size <= i32(qh, QHMEM_LASTSIZE):
            mem_free_quick(qh, set, size)
        else:
            mem_free(qh, set, size)
        store[UInt64](setp, 0)


def set_free2(qh: UInt64, setp_out: SetOut, elemsize: Int32) raises QhullFailure:
    """qh_setfree2: frees the elements (elemsize bytes each) and the set."""
    var setp = out_addr(setp_out)
    var set = load[UInt64](setp)
    if set:
        var elemp = elem_addr(set, 0)
        while True:
            var e = load[UInt64](elemp)
            elemp += 8
            if not e:
                break
            mem_free(qh, e, elemsize)
    set_free(qh, out_at[UInt64](setp))


def set_freelong(qh: UInt64, setp_out: SetOut) raises QhullFailure:
    """qh_setfreelong: frees *setp if it is long memory."""
    var setp = out_addr(setp_out)
    var set = load[UInt64](setp)
    if set:
        var size = set_bytes(set)
        if size > i32(qh, QHMEM_LASTSIZE):
            mem_free(qh, set, size)
            store[UInt64](setp, 0)


def set_in(set: UInt64, setelem: UInt64) -> Int32:
    """qh_setin: 1 if setelem is in set."""
    if set:
        var elemp = elem_addr(set, 0)
        while True:
            var e = load[UInt64](elemp)
            elemp += 8
            if not e:
                break
            if e == setelem:
                return 1
    return 0


def set_index(set: UInt64, atelem: UInt64) -> Int32:
    """qh_setindex: index of atelem, or -1."""
    if not set:
        return -1
    var size = return_size(set)
    if size > maxsize(set):
        return -1
    var elemp = elem_addr(set, 0)
    for i in range(Int(size)):
        var e = load[UInt64](elemp)
        elemp += 8
        if e == atelem:
            return Int32(i)
    return -1


def set_larger(qh: UInt64, oldsetp_out: SetOut) raises QhullFailure:
    """qh_setlarger: replaces *oldsetp by a larger copy, also on qhmem.tempstack."""
    var oldsetp = out_addr(oldsetp_out)
    var newset: UInt64
    var oldset = load[UInt64](oldsetp)
    if oldset:
        var setsize = return_size(oldset)
        set_i32(qh, QHMEM_CNTLARGER, i32(qh, QHMEM_CNTLARGER) + 1)
        set_i32(qh, QHMEM_TOTLARGER, i32(qh, QHMEM_TOTLARGER) + setsize + 1)
        var newsize = larger_quick(qh, setsize)[1]
        newset = set_new(qh, newsize)
        _ = external_call["memcpy", UInt64](elem_addr(newset, 0), elem_addr(oldset, 0),
                                            UInt64(Int(setsize + 1) * 8))
        store[Int32](size_addr(newset), setsize + 1)
        var tempstack = ptr(qh, QHMEM_TEMPSTACK)
        if tempstack:
            var setp = elem_addr(tempstack, 0)
            while True:
                var s = load[UInt64](setp)
                setp += 8
                if not s:
                    break
                if s == oldset:
                    store[UInt64](setp - 8, newset)
        set_free(qh, out_at[UInt64](oldsetp))
    else:
        newset = set_new(qh, 3)
    store[UInt64](oldsetp, newset)


def larger_quick(qh: UInt64, setsize: Int32) -> Tuple[Int32, Int32]:
    """qh_setlarger_quick: (1 if the new size is quick memory, the new size)."""
    var newsize = 2 * setsize
    var lastquickset = (i32(qh, QHMEM_LASTSIZE) - SETT_SIZE) // SETELEM_SIZE
    if newsize <= lastquickset:
        return (Int32(1), newsize)
    if setsize + 4 > lastquickset:
        return (Int32(0), newsize)
    if setsize + setsize // 3 <= lastquickset:
        return (Int32(1), lastquickset)
    return (Int32(0), newsize)


def set_larger_quick(qh: UInt64, setsize: Int32, newsize: UInt64) -> Int32:
    """qh_setlarger_quick(qh, setsize, &newsize)."""
    var result = larger_quick(qh, setsize)
    store[Int32](newsize, result[1])
    return result[0]


def set_last(set: UInt64) -> UInt64:
    """qh_setlast: the last element, or NULL."""
    if set:
        var size = load[Int32](size_addr(set))
        if not size:
            return elem(set, maxsize(set) - 1)
        elif size > 1:
            return elem(set, size - 2)
    return 0


def set_new(qh: UInt64, setsize_in: Int32) raises QhullFailure -> UInt64:
    """qh_setnew: an empty set for setsize elements (more if the quick size class is larger)."""
    var setsize = setsize_in
    if not setsize:
        setsize += 1
    var size = SETT_SIZE + setsize * SETELEM_SIZE
    var set: UInt64
    if size > 0 and size <= i32(qh, QHMEM_LASTSIZE):
        set = mem_alloc_quick(qh, size)
        var idx = load[Int32](ptr(qh, QHMEM_INDEXTABLE) + UInt64(Int(size) * 4))
        var sizereceived = load[Int32](ptr(qh, QHMEM_SIZETABLE) + UInt64(Int(idx) * 4))
        if sizereceived > size:
            setsize += (sizereceived - size) // SETELEM_SIZE
    else:
        set = mem_alloc(qh, size)
    store[Int32](set, setsize)
    store[Int32](elem_addr(set, setsize), 1)
    store[UInt64](elem_addr(set, 0), 0)
    return set


def set_new_delnthsorted(qh: UInt64, set: UInt64, size: Int32, nth: Int32, prepend: Int32) raises QhullFailure -> UInt64:
    """qh_setnew_delnthsorted: a copy of a sorted set without element nth, with prepend free slots in front."""
    var tailsize = size - nth - 1
    if tailsize < 0:
        fprintf(qh, 6176, cptr(ptr(qh, QHMEM_FERR)), cformat("qhull internal error (qh_setnew_delnthsorted): nth %d is out-of-bounds for set:\n"), Int32(nth))
        error_exit_set(qh, set)
    var newsize = size - 1 + prepend
    var newset = set_new(qh, newsize)
    store[Int32](elem_addr(newset, maxsize(newset)), newsize + 1)
    var oldp = elem_addr(set, 0)
    var newp = elem_addr(newset, 0) + UInt64(Int(prepend) * 8)
    _ = external_call["memcpy", UInt64](newp, oldp, UInt64(Int(nth) * 8))
    newp += UInt64(Int(nth) * 8)
    oldp += UInt64(Int(nth) * 8) + 8
    _ = external_call["memcpy", UInt64](newp, oldp, UInt64(Int(tailsize) * 8))
    newp += UInt64(Int(tailsize) * 8)
    store[UInt64](newp, 0)
    return newset


def set_print(qh: UInt64, fp: UInt64, string: UInt64, set: UInt64) raises QhullFailure:
    """qh_setprint: prints the set's address, sizes and elements."""
    if not set:
        fprintf(qh, 9346, cptr(fp), cformat("%s set is null\n"), cptr(string))
    else:
        var size = return_size(set)
        fprintf(qh, 9347, cptr(fp), cformat("%s set=%p maxsize=%d size=%d elems="), cptr(string), cptr(set), Int32(maxsize(set)), Int32(size))
        if size > maxsize(set):
            size = maxsize(set) + 1
        for k in range(Int(size)):
            fprintf(qh, 9348, cptr(fp), cformat(" %p"), cptr(elem(set, Int32(k))))
        fprintf(qh, 9349, cptr(fp), cformat("\n"))


def set_replace(qh: UInt64, set: UInt64, oldelem: UInt64, newelem: UInt64) raises QhullFailure:
    """qh_setreplace: replaces oldelem by newelem."""
    var elemp = elem_addr(set, 0)
    while load[UInt64](elemp) != oldelem and load[UInt64](elemp):
        elemp += 8
    if load[UInt64](elemp):
        store[UInt64](elemp, newelem)
    else:
        fprintf(qh, 6177, cptr(ptr(qh, QHMEM_FERR)), cformat("qhull internal error (qh_setreplace): elem %p not found in set\n"), cptr(oldelem))
        error_exit_set(qh, set)


def set_size(qh: UInt64, set: UInt64) raises QhullFailure -> Int32:
    """qh_setsize: number of elements (0 for NULL)."""
    if not set:
        return 0
    var size = load[Int32](size_addr(set))
    if size:
        size -= 1
        if size > maxsize(set):
            var ferr = ptr(qh, QHMEM_FERR)
            fprintf(qh, 6178, cptr(ferr), cformat("qhull internal error (qh_setsize): current set size %d is greater than maximum size %d\n"), Int32(size), Int32(maxsize(set)))
            set_print(qh, ferr, cstr("set: "), set)
            errexit(qh, qh_ERRqhull)
    else:
        size = maxsize(set)
    return size


def set_temp(qh: UInt64, setsize: Int32) raises QhullFailure -> UInt64:
    """qh_settemp: a new set pushed on qhmem.tempstack."""
    var newset = set_new(qh, setsize)
    set_append(qh, out_at[UInt64](qh + UInt64(QHMEM_TEMPSTACK)), newset)
    if i32(qh, QHMEM_ISTRACING) >= 5:
        fprintf(qh, 8123, cptr(ptr(qh, QHMEM_FERR)), cformat("qh_settemp: temp set %p of %d elements, depth %d\n"), cptr(newset), Int32(maxsize(newset)), Int32(set_size(qh, ptr(qh, QHMEM_TEMPSTACK))))
    return newset


def set_tempfree(qh: UInt64, setp_out: SetOut) raises QhullFailure:
    """qh_settempfree: pops *setp from qhmem.tempstack (it must be on top) and frees it."""
    var setp = out_addr(setp_out)
    var set = load[UInt64](setp)
    if not set:
        return
    var stackedset = set_temppop(qh)
    if stackedset != set:
        set_temppush(qh, stackedset)
        fprintf(qh, 6179, cptr(ptr(qh, QHMEM_FERR)), cformat("qhull internal error (qh_settempfree): set %p(size %d) was not last temporary allocated(depth %d, set %p, size %d)\n"), cptr(set), Int32(set_size(qh, set)), Int32(set_size(qh, ptr(qh, QHMEM_TEMPSTACK)) + 1), cptr(stackedset), Int32(set_size(qh, stackedset)))
        errexit(qh, qh_ERRqhull)
    set_free(qh, out_at[UInt64](setp))


def set_tempfree_all(qh: UInt64) raises QhullFailure:
    """qh_settempfree_all: frees every temporary set and the stack."""
    var tempstack = ptr(qh, QHMEM_TEMPSTACK)
    if tempstack:
        var setp = elem_addr(tempstack, 0)
        while True:
            var s = Array[UInt64, 1](fill=load[UInt64](setp))
            setp += 8
            if not s[0]:
                break
            set_free(qh, out_ptr(s))
    set_free(qh, out_at[UInt64](qh + UInt64(QHMEM_TEMPSTACK)))


def set_temppop(qh: UInt64) raises QhullFailure -> UInt64:
    """qh_settemppop: pops the top of qhmem.tempstack."""
    var stackedset = set_dellast(ptr(qh, QHMEM_TEMPSTACK))
    var ferr = ptr(qh, QHMEM_FERR)
    if not stackedset:
        fprintf(qh, 6180, cptr(ferr), cformat("qhull internal error (qh_settemppop): pop from empty temporary stack\n"))
        errexit(qh, qh_ERRqhull)
    if i32(qh, QHMEM_ISTRACING) >= 5:
        fprintf(qh, 8124, cptr(ferr), cformat("qh_settemppop: depth %d temp set %p of %d elements\n"), Int32(set_size(qh, ptr(qh, QHMEM_TEMPSTACK)) + 1), cptr(stackedset), Int32(set_size(qh, stackedset)))
    return stackedset


def set_temppush(qh: UInt64, set: UInt64) raises QhullFailure:
    """qh_settemppush: pushes set on qhmem.tempstack."""
    var ferr = ptr(qh, QHMEM_FERR)
    if not set:
        fprintf(qh, 6267, cptr(ferr), cformat("qhull error (qh_settemppush): can not push a NULL temp\n"))
        errexit(qh, qh_ERRqhull)
    set_append(qh, out_at[UInt64](qh + UInt64(QHMEM_TEMPSTACK)), set)
    if i32(qh, QHMEM_ISTRACING) >= 5:
        fprintf(qh, 8125, cptr(ferr), cformat("qh_settemppush: depth %d temp set %p of %d elements\n"), Int32(set_size(qh, ptr(qh, QHMEM_TEMPSTACK))), cptr(set), Int32(set_size(qh, set)))


def set_truncate(qh: UInt64, set: UInt64, size: Int32) raises QhullFailure:
    """qh_settruncate: keeps the first size elements."""
    if size < 0 or size > maxsize(set):
        fprintf(qh, 6181, cptr(ptr(qh, QHMEM_FERR)), cformat("qhull internal error (qh_settruncate): size %d out of bounds for set:\n"), Int32(size))
        error_exit_set(qh, set)
    store[Int32](elem_addr(set, maxsize(set)), size + 1)
    store[UInt64](elem_addr(set, size), 0)


def set_unique(qh: UInt64, setp_out: SetOut, e: UInt64) raises QhullFailure -> Int32:
    """qh_setunique: appends e unless it is in the set; 1 if appended."""
    var setp = out_addr(setp_out)
    if not set_in(load[UInt64](setp), e):
        set_append(qh, out_at[UInt64](setp), e)
        return 1
    return 0


def set_zero(qh: UInt64, set: UInt64, idx: Int32, size: Int32) raises QhullFailure:
    """qh_setzero: size becomes size, elements idx..size (the terminator included) NULL."""
    if idx < 0 or idx >= size or size > maxsize(set):
        fprintf(qh, 6182, cptr(ptr(qh, QHMEM_FERR)), cformat("qhull internal error (qh_setzero): index %d or size %d out of bounds for set:\n"), Int32(idx), Int32(size))
        error_exit_set(qh, set)
    store[Int32](elem_addr(set, maxsize(set)), size + 1)
    var count = size - idx + 1
    _ = external_call["memset", UInt64](elem_addr(set, idx), Int32(0), UInt64(Int(count) * 8))

# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull's sets (qset_r.c): what grows, shrinks, compares and frees a Set, whose layout is that of a C setT (refs.mojo).
Where the C takes a setT **, the set is a mut parameter."""
from cstdio import cformat
from qhull_errors import QhullFailure
from std.ffi import external_call
from qhull import cstr, errexit, fprintf
from qhull_layout import SET_SIZE, SETelemsize, qh_ERRqhull
from qhull_mem import mem_alloc, mem_free, mem_alloc_quick, mem_free_quick
from refs import Ref, Set, copy_elements
from structs import QhT

comptime SETT_SIZE: Int32 = Int32(SET_SIZE)
comptime SETELEM_SIZE: Int32 = SETelemsize


def error_exit_set[T: AnyType](qh: Ref[QhT], set: Set[T]) raises QhullFailure:
    set_print(qh, qh[].qhmem.ferr, cstr(""), set)
    errexit(qh, qh_ERRqhull)


def make_room[T: AnyType](qh: Ref[QhT], mut set: Set[T]) raises QhullFailure:
    """For one more element."""
    if not set or set.size_slot() == 0:
        set_larger(qh, set)


# --- qset_r.c ---

def set_addnth[T: AnyType](qh: Ref[QhT], mut set: Set[T], nth: Int32, newelem: Ref[T]) raises QhullFailure:
    """qh_setaddnth: inserts newelem at nth, shifting the later elements up."""
    make_room(qh, set)
    var oldsize = set.size_slot() - 1
    if nth < 0 or nth > oldsize:
        fprintf(qh, 6171, qh[].qhmem.ferr.address, cformat("qhull internal error (qh_setaddnth): nth %d is out-of-bounds for set:\n"), Int32(nth))
        error_exit_set(qh, set)
    set.size_slot() += 1
    for i in range(Int(oldsize), Int(nth) - 1, -1):
        set[i + 1] = set[i]
    set[Int(nth)] = newelem


def set_addsorted[T: AnyType](qh: Ref[QhT], mut set: Set[T], newelem: Ref[T]) raises QhullFailure:
    """qh_setaddsorted: adds newelem to a set sorted by address, unless it is already there."""
    var newindex = Int32(0)
    for e in set:
        if e == newelem:
            return
        if e.address > newelem.address:
            break
        newindex += 1
    set_addnth(qh, set, newindex, newelem)


def set_append[T: AnyType](qh: Ref[QhT], mut set: Set[T], newelem: Ref[T]) raises QhullFailure:
    """qh_setappend: appends newelem (a NULL newelem is ignored)."""
    if not newelem:
        return
    make_room(qh, set)
    var count = Int(set.size_slot())
    set.size_slot() = Int32(count + 1)
    set[count - 1] = newelem
    set[count] = None


def set_append_set[T: AnyType](qh: Ref[QhT], mut set: Set[T], set_a: Set[T]) raises QhullFailure:
    """qh_setappend_set: appends the elements of set_a."""
    if not set_a:
        return
    var size_a = set_a.size()
    if not set:
        set = set_new[T](qh, size_a)
    var size = set.size()
    if size + size_a > set.maxsize():
        var oldset = set
        set = set_copy(qh, set, size_a)
        set_free(qh, oldset)
    if size_a > 0:
        set.size_slot() = size + size_a + 1
        copy_elements(set.slots() + Int(size), set_a.slots(), Int(size_a + 1))


def set_append2ndlast[T: AnyType](qh: Ref[QhT], mut set: Set[T], newelem: Ref[T]) raises QhullFailure:
    """qh_setappend2ndlast: makes newelem the next-to-last element."""
    make_room(qh, set)
    var count = Int(set.size_slot())
    set.size_slot() = Int32(count + 1)
    set[count - 1] = set[count - 2]
    set[count] = None
    set[count - 2] = newelem


def set_check[T: AnyType](qh: Ref[QhT], set: Set[T], tname: Ref[UInt8], id: UInt32) raises QhullFailure:
    """qh_setcheck: size within maxsize and NULL terminated."""
    if not set:
        return
    var size = set.size()
    var maxs = set.maxsize()
    var waserr = False
    var ferr = qh[].qhmem.ferr
    if size > maxs or not maxs:
        fprintf(qh, 6172, ferr.address, cformat("qhull internal error (qh_setcheck): actual size %d of %s%d is greater than max size %d\n"), Int32(size), tname.address, Int32(id), Int32(maxs))
        waserr = True
    elif set[Int(size)]:
        fprintf(qh, 6173, ferr.address, cformat("qhull internal error (qh_setcheck): %s%d(size %d max %d) is not null terminated.\n"), tname.address, Int32(id), Int32(size - 1), Int32(maxs))
        waserr = True
    if waserr:
        set_print(qh, ferr, cstr("ERRONEOUS"), set)
        errexit(qh, qh_ERRqhull)


def set_compact[T: AnyType](qh: Ref[QhT], set: Set[T]) raises QhullFailure:
    """qh_setcompact: removes the NULL elements."""
    if not set:
        return
    var kept = 0
    # as in C, up to the first NULL at or behind the end, which a set of a wrong size has farther on
    var i = 0
    var size = Int(set.size())
    while True:
        var e = set[i]
        i += 1
        set[kept] = e
        if e:
            kept += 1
        elif i > size:
            break
    set_truncate(qh, set, Int32(kept))


def set_copy[T: AnyType](qh: Ref[QhT], set: Set[T], extra: Int32) raises QhullFailure -> Set[T]:
    """qh_setcopy: a copy of set with room for extra more elements."""
    var size = set.size()
    var newset = set_new[T](qh, size + (extra if extra >= 0 else Int32(0)))
    newset.size_slot() = size + 1
    copy_elements(newset.slots(), set.slots(), Int(size + 1))
    return newset


@inline(.always)
def decrement_size[T: AnyType](set: Set[T]):
    """if ((sizep->i--) == 0) sizep->i= set->maxsize;  (a full set has size maxsize)."""
    var i = set.size_slot()
    set.size_slot() = i - 1 if i else set.maxsize()


def set_del[T: AnyType](set: Set[T], oldelem: Ref[T]) -> Ref[T]:
    """qh_setdel: deletes oldelem from an unsorted set (the last element takes its place)."""
    if not set:
        return None
    var i = set.place_of(oldelem)
    if not set[i]:
        return None
    decrement_size(set)
    var last = Int(set.size_slot()) - 1
    set[i] = set[last]
    set[last] = None
    return oldelem


def set_dellast[T: AnyType](set: Set[T]) -> Ref[T]:
    """qh_setdellast: deletes and returns the last element."""
    if not set or not set[0]:
        return None
    var last = Int(set.size()) - 1
    var e = set[last]
    set[last] = None
    set.size_slot() = Int32(last + 1)
    return e


def set_delnth[T: AnyType](qh: Ref[QhT], set: Set[T], nth: Int32) raises QhullFailure -> Ref[T]:
    """qh_setdelnth: deletes the nth element of an unsorted set."""
    decrement_size(set)
    var size = set.size_slot()
    if nth < 0 or nth >= size:
        fprintf(qh, 6174, qh[].qhmem.ferr.address, cformat("qhull internal error (qh_setdelnth): nth %d is out-of-bounds for set:\n"), Int32(nth))
        error_exit_set(qh, set)
    var last = Int(set.size_slot()) - 1
    var e = set[Int(nth)]
    set[Int(nth)] = set[last]
    set[last] = None
    return e


@inline(.always)
def close_gap[T: AnyType](set: Set[T], start: Int):
    """All behind start, the NULL too, one place down."""
    var i = start
    while True:
        var e = set[i + 1]
        set[i] = e
        i += 1
        if not e:
            break


def set_delnthsorted[T: AnyType](qh: Ref[QhT], set: Set[T], nth: Int32) raises QhullFailure -> Ref[T]:
    """qh_setdelnthsorted: deletes the nth element of a sorted set."""
    var i = set.size_slot()
    if nth < 0 or (i and nth >= i - 1) or nth >= set.maxsize():
        fprintf(qh, 6175, qh[].qhmem.ferr.address, cformat("qhull internal error (qh_setdelnthsorted): nth %d is out-of-bounds for set:\n"), Int32(nth))
        error_exit_set(qh, set)
    var e = set[Int(nth)]
    close_gap(set, Int(nth))
    decrement_size(set)
    return e


def set_delsorted[T: AnyType](set: Set[T], oldelem: Ref[T]) -> Ref[T]:
    """qh_setdelsorted: deletes oldelem from a sorted set."""
    if not set:
        return None
    var i = set.place_of(oldelem)
    if not set[i]:
        return None
    close_gap(set, i)
    decrement_size(set)
    return oldelem


def set_duplicate[T: AnyType](qh: Ref[QhT], set: Set[T], elemsize: Int32) raises QhullFailure -> Set[T]:
    """qh_setduplicate: a new set of copies of the elements (elemsize bytes each)."""
    var size = set_size(qh, set)
    if not size:
        return None
    var newset = set_new[T](qh, size)
    for e in set:
        var copied = mem_alloc[T](qh, elemsize)
        copy_elements(copied.of[UInt8](), e.of[UInt8](), Int(elemsize))
        set_append(qh, newset, copied)
    return newset


def set_endpointer[T: AnyType](set: Set[T]) -> Ref[Ref[T]]:
    """qh_setendpointer: address of the NULL terminator."""
    return set.slots() + Int(set.size())


def set_equal[T: AnyType](set_a: Set[T], set_b: Set[T]) -> Int32:
    """qh_setequal: same elements in the same order."""
    var size_a = set_a.size() if set_a else Int32(0)
    var size_b = set_b.size() if set_b else Int32(0)
    if size_a != size_b:
        return 0
    if not size_a:
        return 1
    return Int32(external_call["memcmp", Int32](set_a.slots(), set_b.slots(), UInt64(Int(size_a) * 8)) == 0)


def set_equal_except[T: AnyType](
    set_a: Set[T], skipelem_a: Ref[T], set_b: Set[T], skipelem_b_in: Ref[T]
) -> Int32:
    """qh_setequal_except: equal except for one element each (skipelem_b may be found)."""
    var skipelem_b = skipelem_b_in
    var a = 0
    var b = 0
    var skip = 0
    while True:
        if set_a[a] == skipelem_a:
            skip += 1
            a += 1
        if skipelem_b:
            if set_b[b] == skipelem_b:
                skip += 1
                b += 1
        elif set_a[a] != set_b[b]:
            skip += 1
            skipelem_b = set_b[b]
            b += 1
            if not skipelem_b:
                return 0
        if not set_a[a]:
            break
        if set_a[a] != set_b[b]:
            return 0
        a += 1
        b += 1
    return Int32(skip == 2 and not set_b[b])


def set_equal_skip[T: AnyType](set_a: Set[T], skip_a: Int32, set_b: Set[T], skip_b: Int32) -> Int32:
    """qh_setequal_skip: equal except for element skip_a of set_a and skip_b of set_b."""
    var a = 0
    var b = 0
    while True:
        if a == Int(skip_a):
            a += 1
        if b == Int(skip_b):
            b += 1
        if not set_a[a]:
            break
        if set_a[a] != set_b[b]:
            return 0
        a += 1
        b += 1
    return Int32(not set_b[b])


@inline(.always)
def set_bytes[T: AnyType](set: Set[T]) -> Int32:
    """(int)sizeof(setT) + set->maxsize * SETelemsize."""
    return SETT_SIZE + set.maxsize() * SETELEM_SIZE


def set_free[T: AnyType](qh: Ref[QhT], mut set: Set[T]) raises QhullFailure:
    """qh_setfree: frees the set, which is NULL then."""
    if set:
        var size = set_bytes(set)
        if size <= qh[].qhmem.LASTsize:
            mem_free_quick(qh, set.memory(), size)
        else:
            mem_free(qh, set.memory(), size)
        set = None


def set_free2[T: AnyType](qh: Ref[QhT], mut set: Set[T], elemsize: Int32) raises QhullFailure:
    """qh_setfree2: frees the elements (elemsize bytes each) and the set."""
    for e in set:
        mem_free(qh, e, elemsize)
    set_free(qh, set)


def set_freelong[T: AnyType](qh: Ref[QhT], mut set: Set[T]) raises QhullFailure:
    """qh_setfreelong: frees the set if it is long memory."""
    if set and set_bytes(set) > qh[].qhmem.LASTsize:
        mem_free(qh, set.memory(), set_bytes(set))
        set = None


def set_in[T: AnyType](set: Set[T], setelem: Ref[T]) -> Bool:
    """qh_setin."""
    for e in set:
        if e == setelem:
            return True
    return False


def set_index[T: AnyType](set: Set[T], atelem: Ref[T]) -> Int32:
    """qh_setindex: index of atelem, or -1."""
    if not set:
        return -1
    var size = set.size()
    if size > set.maxsize():
        return -1
    for i in range(Int(size)):
        if set[i] == atelem:
            return Int32(i)
    return -1


def set_larger[T: AnyType](qh: Ref[QhT], mut set: Set[T]) raises QhullFailure:
    """qh_setlarger: replaces the set by a larger copy, also on qhmem.tempstack."""
    if not set:
        set = set_new[T](qh, 3)
        return
    var oldset = set
    var setsize = oldset.size()
    qh[].qhmem.cntlarger += 1
    qh[].qhmem.totlarger += setsize + 1
    var newset = set_new[T](qh, larger_quick(qh, setsize)[1])
    copy_elements(newset.slots(), oldset.slots(), Int(setsize + 1))
    newset.size_slot() = setsize + 1
    var tempstack = qh[].qhmem.tempstack
    if tempstack:
        var i = 0
        while tempstack[i]:
            if tempstack[i] == oldset.memory():
                tempstack[i] = newset.memory()
            i += 1
    set_free(qh, oldset)
    set = newset


def larger_quick(qh: Ref[QhT], setsize: Int32) -> Tuple[Int32, Int32]:
    """qh_setlarger_quick: (1 if the new size is quick memory, the new size)."""
    var newsize = 2 * setsize
    var lastquickset = (qh[].qhmem.LASTsize - SETT_SIZE) // SETELEM_SIZE
    if newsize <= lastquickset:
        return (Int32(1), newsize)
    if setsize + 4 > lastquickset:
        return (Int32(0), newsize)
    if setsize + setsize // 3 <= lastquickset:
        return (Int32(1), lastquickset)
    return (Int32(0), newsize)


def set_larger_quick(qh: Ref[QhT], setsize: Int32, mut newsize: Int32) -> Int32:
    """qh_setlarger_quick(qh, setsize, &newsize)."""
    var result = larger_quick(qh, setsize)
    newsize = result[1]
    return result[0]


def set_last[T: AnyType](set: Set[T]) -> Ref[T]:
    """qh_setlast: the last element, or NULL."""
    if set:
        var size = set.size()
        if size > 0:
            return set[Int(size) - 1]
    return None


def set_new[T: AnyType](qh: Ref[QhT], setsize_in: Int32) raises QhullFailure -> Set[T]:
    """qh_setnew: an empty set for setsize elements (more if the quick size class is larger)."""
    var setsize = setsize_in
    if not setsize:
        setsize += 1
    var size = SETT_SIZE + setsize * SETELEM_SIZE
    var set: Set[T]
    if size > 0 and size <= qh[].qhmem.LASTsize:
        set = Set[T](mem_alloc_quick[NoneType](qh, size).address)
        var sizereceived = qh[].qhmem.sizetable[Int(qh[].qhmem.indextable[Int(size)])]
        if sizereceived > size:
            setsize += (sizereceived - size) // SETELEM_SIZE
    else:
        set = Set[T](mem_alloc[NoneType](qh, size).address)
    set.maxsize() = setsize
    set.size_slot() = 1
    set[0] = None
    return set


def set_new_delnthsorted[T: AnyType](
    qh: Ref[QhT], set: Set[T], size: Int32, nth: Int32, prepend: Int32
) raises QhullFailure -> Set[T]:
    """qh_setnew_delnthsorted: a copy of a sorted set without element nth, with prepend free slots in front."""
    var tailsize = size - nth - 1
    if tailsize < 0:
        fprintf(qh, 6176, qh[].qhmem.ferr.address, cformat("qhull internal error (qh_setnew_delnthsorted): nth %d is out-of-bounds for set:\n"), Int32(nth))
        error_exit_set(qh, set)
    var newsize = size - 1 + prepend
    var newset = set_new[T](qh, newsize)
    newset.size_slot() = newsize + 1
    var tail = newset.slots() + Int(prepend + nth)
    copy_elements(newset.slots() + Int(prepend), set.slots(), Int(nth))
    copy_elements(tail, set.slots() + Int(nth) + 1, Int(tailsize))
    tail[Int(tailsize)] = None
    return newset


def set_print[T: AnyType](qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8], set: Set[T]) raises QhullFailure:
    """qh_setprint: prints the set's address, sizes and elements."""
    if not set:
        fprintf(qh, 9346, fp.address, cformat("%s set is null\n"), string.address)
        return
    var size = set.size()
    fprintf(qh, 9347, fp.address, cformat("%s set=%p maxsize=%d size=%d elems="), string.address, set.address, Int32(set.maxsize()), Int32(size))
    if size > set.maxsize():
        size = set.maxsize() + 1
    for k in range(Int(size)):
        fprintf(qh, 9348, fp.address, cformat(" %p"), set[k].address)
    fprintf(qh, 9349, fp.address, cformat("\n"))


def set_replace[T: AnyType](qh: Ref[QhT], set: Set[T], oldelem: Ref[T], newelem: Ref[T]) raises QhullFailure:
    """qh_setreplace: replaces oldelem by newelem."""
    var i = set.place_of(oldelem)
    if set[i]:
        set[i] = newelem
    else:
        fprintf(qh, 6177, qh[].qhmem.ferr.address, cformat("qhull internal error (qh_setreplace): elem %p not found in set\n"), oldelem.address)
        error_exit_set(qh, set)


def set_size[T: AnyType](qh: Ref[QhT], set: Set[T]) raises QhullFailure -> Int32:
    """qh_setsize: number of elements (0 for NULL)."""
    if not set:
        return 0
    var size = set.size()
    if size > set.maxsize():
        var ferr = qh[].qhmem.ferr
        fprintf(qh, 6178, ferr.address, cformat("qhull internal error (qh_setsize): current set size %d is greater than maximum size %d\n"), Int32(size), Int32(set.maxsize()))
        set_print(qh, ferr, cstr("set: "), set)
        errexit(qh, qh_ERRqhull)
    return size


def set_temp[T: AnyType](qh: Ref[QhT], setsize: Int32) raises QhullFailure -> Set[T]:
    """qh_settemp: a new set pushed on qhmem.tempstack."""
    var newset = set_new[T](qh, setsize)
    set_append(qh, qh[].qhmem.tempstack, newset.memory())
    if qh[].qhmem.IStracing >= 5:
        fprintf(qh, 8123, qh[].qhmem.ferr.address, cformat("qh_settemp: temp set %p of %d elements, depth %d\n"), newset.address, Int32(newset.maxsize()), Int32(set_size(qh, qh[].qhmem.tempstack)))
    return newset


def set_tempfree[T: AnyType](qh: Ref[QhT], mut set: Set[T]) raises QhullFailure:
    """qh_settempfree: pops the set from qhmem.tempstack (it must be on top) and frees it."""
    if not set:
        return
    var stackedset = set_temppop[T](qh)
    if stackedset != set:
        set_temppush(qh, stackedset)
        fprintf(qh, 6179, qh[].qhmem.ferr.address, cformat("qhull internal error (qh_settempfree): set %p(size %d) was not last temporary allocated(depth %d, set %p, size %d)\n"), set.address, Int32(set_size(qh, set)), Int32(set_size(qh, qh[].qhmem.tempstack) + 1), stackedset.address, Int32(set_size(qh, stackedset)))
        errexit(qh, qh_ERRqhull)
    set_free(qh, set)


def set_tempfree_all(qh: Ref[QhT]) raises QhullFailure:
    """qh_settempfree_all: frees every temporary set and the stack."""
    for memory in qh[].qhmem.tempstack:
        var set = Set[NoneType](memory.address)
        set_free(qh, set)
    set_free(qh, qh[].qhmem.tempstack)


def set_temppop[T: AnyType](qh: Ref[QhT]) raises QhullFailure -> Set[T]:
    """qh_settemppop: pops the top of qhmem.tempstack."""
    var stackedset = Set[T](set_dellast(qh[].qhmem.tempstack).address)
    var ferr = qh[].qhmem.ferr
    if not stackedset:
        fprintf(qh, 6180, ferr.address, cformat("qhull internal error (qh_settemppop): pop from empty temporary stack\n"))
        errexit(qh, qh_ERRqhull)
    if qh[].qhmem.IStracing >= 5:
        fprintf(qh, 8124, ferr.address, cformat("qh_settemppop: depth %d temp set %p of %d elements\n"), Int32(set_size(qh, qh[].qhmem.tempstack) + 1), stackedset.address, Int32(set_size(qh, stackedset)))
    return stackedset


def set_temppush[T: AnyType](qh: Ref[QhT], set: Set[T]) raises QhullFailure:
    """qh_settemppush: pushes set on qhmem.tempstack."""
    var ferr = qh[].qhmem.ferr
    if not set:
        fprintf(qh, 6267, ferr.address, cformat("qhull error (qh_settemppush): can not push a NULL temp\n"))
        errexit(qh, qh_ERRqhull)
    set_append(qh, qh[].qhmem.tempstack, set.memory())
    if qh[].qhmem.IStracing >= 5:
        fprintf(qh, 8125, ferr.address, cformat("qh_settemppush: depth %d temp set %p of %d elements\n"), Int32(set_size(qh, qh[].qhmem.tempstack)), set.address, Int32(set_size(qh, set)))


def set_truncate[T: AnyType](qh: Ref[QhT], set: Set[T], size: Int32) raises QhullFailure:
    """qh_settruncate: keeps the first size elements."""
    if size < 0 or size > set.maxsize():
        fprintf(qh, 6181, qh[].qhmem.ferr.address, cformat("qhull internal error (qh_settruncate): size %d out of bounds for set:\n"), Int32(size))
        error_exit_set(qh, set)
    set.truncate(size)


def set_unique[T: AnyType](qh: Ref[QhT], mut set: Set[T], e: Ref[T]) raises QhullFailure -> Bool:
    """qh_setunique: appends e unless it is in the set; True if appended."""
    if set_in(set, e):
        return False
    set_append(qh, set, e)
    return True


def set_zero[T: AnyType](qh: Ref[QhT], set: Set[T], idx: Int32, size: Int32) raises QhullFailure:
    """qh_setzero: size becomes size, elements idx..size (the terminator included) NULL."""
    if idx < 0 or idx >= size or size > set.maxsize():
        fprintf(qh, 6182, qh[].qhmem.ferr.address, cformat("qhull internal error (qh_setzero): index %d or size %d out of bounds for set:\n"), Int32(idx), Int32(size))
        error_exit_set(qh, set)
    set.size_slot() = size + 1
    for i in range(Int(idx), Int(size) + 1):
        set[i] = None

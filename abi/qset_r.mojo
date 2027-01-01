# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull qset_r.c: the C symbols, bodies in qhull/qhull_set.mojo."""
from qhull_errors import jump_failure
from qhull_set import (
    set_addnth, set_addsorted, set_append, set_append_set, set_append2ndlast, set_check, set_compact, set_copy,
    set_del, set_dellast, set_delnth, set_delnthsorted, set_delsorted, set_duplicate, set_endpointer, set_equal,
    set_equal_except, set_equal_skip, set_free, set_free2, set_freelong, set_in, set_index, set_larger,
    set_larger_quick, set_last, set_new, set_new_delnthsorted, set_print, set_replace, set_size, set_temp,
    set_tempfree, set_tempfree_all, set_temppop, set_temppush, set_truncate, set_unique, set_zero,
)
from refs import Ref, Set
from structs import QhT


@export("qh_setaddnth")
def qh_setaddnth(qh: Ref[QhT], setp: Ref[Set[NoneType]], nth: Int32, newelem: Ref[NoneType]) abi("C"):
    try:
        set_addnth(qh, setp[], nth, newelem)
    except failure:
        jump_failure(failure)


@export("qh_setaddsorted")
def qh_setaddsorted(qh: Ref[QhT], setp: Ref[Set[NoneType]], newelem: Ref[NoneType]) abi("C"):
    try:
        set_addsorted(qh, setp[], newelem)
    except failure:
        jump_failure(failure)


@export("qh_setappend")
def qh_setappend(qh: Ref[QhT], setp: Ref[Set[NoneType]], newelem: Ref[NoneType]) abi("C"):
    try:
        set_append(qh, setp[], newelem)
    except failure:
        jump_failure(failure)


@export("qh_setappend_set")
def qh_setappend_set(qh: Ref[QhT], setp: Ref[Set[NoneType]], set_a: Set[NoneType]) abi("C"):
    try:
        set_append_set(qh, setp[], set_a)
    except failure:
        jump_failure(failure)


@export("qh_setappend2ndlast")
def qh_setappend2ndlast(qh: Ref[QhT], setp: Ref[Set[NoneType]], newelem: Ref[NoneType]) abi("C"):
    try:
        set_append2ndlast(qh, setp[], newelem)
    except failure:
        jump_failure(failure)


@export("qh_setcheck")
def qh_setcheck(qh: Ref[QhT], set: Set[NoneType], tname: Ref[UInt8], id: UInt32) abi("C"):
    try:
        set_check(qh, set, tname, id)
    except failure:
        jump_failure(failure)


@export("qh_setcompact")
def qh_setcompact(qh: Ref[QhT], set: Set[NoneType]) abi("C"):
    try:
        set_compact(qh, set)
    except failure:
        jump_failure(failure)


@export("qh_setcopy")
def qh_setcopy(qh: Ref[QhT], set: Set[NoneType], extra: Int32) abi("C") -> Set[NoneType]:
    try:
        return set_copy(qh, set, extra)
    except failure:
        jump_failure(failure)
    return None


@export("qh_setdel")
def qh_setdel(set: Set[NoneType], oldelem: Ref[NoneType]) abi("C") -> Ref[NoneType]:
    return set_del(set, oldelem)


@export("qh_setdellast")
def qh_setdellast(set: Set[NoneType]) abi("C") -> Ref[NoneType]:
    return set_dellast(set)


@export("qh_setdelnth")
def qh_setdelnth(qh: Ref[QhT], set: Set[NoneType], nth: Int32) abi("C") -> Ref[NoneType]:
    try:
        return set_delnth(qh, set, nth)
    except failure:
        jump_failure(failure)
    return None


@export("qh_setdelnthsorted")
def qh_setdelnthsorted(qh: Ref[QhT], set: Set[NoneType], nth: Int32) abi("C") -> Ref[NoneType]:
    try:
        return set_delnthsorted(qh, set, nth)
    except failure:
        jump_failure(failure)
    return None


@export("qh_setdelsorted")
def qh_setdelsorted(set: Set[NoneType], oldelem: Ref[NoneType]) abi("C") -> Ref[NoneType]:
    return set_delsorted(set, oldelem)


@export("qh_setduplicate")
def qh_setduplicate(qh: Ref[QhT], set: Set[NoneType], elemsize: Int32) abi("C") -> Set[NoneType]:
    try:
        return set_duplicate(qh, set, elemsize)
    except failure:
        jump_failure(failure)
    return None


@export("qh_setendpointer")
def qh_setendpointer(set: Set[NoneType]) abi("C") -> Ref[Ref[NoneType]]:
    return set_endpointer(set)


@export("qh_setequal")
def qh_setequal(set_a: Set[NoneType], set_b: Set[NoneType]) abi("C") -> Int32:
    return set_equal(set_a, set_b)


@export("qh_setequal_except")
def qh_setequal_except(
    set_a: Set[NoneType], skipelem_a: Ref[NoneType], set_b: Set[NoneType], skipelem_b: Ref[NoneType]
) abi("C") -> Int32:
    return set_equal_except(set_a, skipelem_a, set_b, skipelem_b)


@export("qh_setequal_skip")
def qh_setequal_skip(set_a: Set[NoneType], skip_a: Int32, set_b: Set[NoneType], skip_b: Int32) abi("C") -> Int32:
    return set_equal_skip(set_a, skip_a, set_b, skip_b)


@export("qh_setfree")
def qh_setfree(qh: Ref[QhT], setp: Ref[Set[NoneType]]) abi("C"):
    try:
        set_free(qh, setp[])
    except failure:
        jump_failure(failure)


@export("qh_setfree2")
def qh_setfree2(qh: Ref[QhT], setp: Ref[Set[NoneType]], elemsize: Int32) abi("C"):
    try:
        set_free2(qh, setp[], elemsize)
    except failure:
        jump_failure(failure)


@export("qh_setfreelong")
def qh_setfreelong(qh: Ref[QhT], setp: Ref[Set[NoneType]]) abi("C"):
    try:
        set_freelong(qh, setp[])
    except failure:
        jump_failure(failure)


@export("qh_setin")
def qh_setin(set: Set[NoneType], setelem: Ref[NoneType]) abi("C") -> Int32:
    return Int32(set_in(set, setelem))


@export("qh_setindex")
def qh_setindex(set: Set[NoneType], atelem: Ref[NoneType]) abi("C") -> Int32:
    return set_index(set, atelem)


@export("qh_setlarger")
def qh_setlarger(qh: Ref[QhT], oldsetp: Ref[Set[NoneType]]) abi("C"):
    try:
        set_larger(qh, oldsetp[])
    except failure:
        jump_failure(failure)


@export("qh_setlarger_quick")
def qh_setlarger_quick(qh: Ref[QhT], setsize: Int32, newsize: Ref[Int32]) abi("C") -> Int32:
    return set_larger_quick(qh, setsize, newsize[])


@export("qh_setlast")
def qh_setlast(set: Set[NoneType]) abi("C") -> Ref[NoneType]:
    return set_last(set)


@export("qh_setnew")
def qh_setnew(qh: Ref[QhT], setsize: Int32) abi("C") -> Set[NoneType]:
    try:
        return set_new[NoneType](qh, setsize)
    except failure:
        jump_failure(failure)
    return None


@export("qh_setnew_delnthsorted")
def qh_setnew_delnthsorted(
    qh: Ref[QhT], set: Set[NoneType], size: Int32, nth: Int32, prepend: Int32
) abi("C") -> Set[NoneType]:
    try:
        return set_new_delnthsorted(qh, set, size, nth, prepend)
    except failure:
        jump_failure(failure)
    return None


@export("qh_setprint")
def qh_setprint(qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8], set: Set[NoneType]) abi("C"):
    try:
        set_print(qh, fp, string, set)
    except failure:
        jump_failure(failure)


@export("qh_setreplace")
def qh_setreplace(qh: Ref[QhT], set: Set[NoneType], oldelem: Ref[NoneType], newelem: Ref[NoneType]) abi("C"):
    try:
        set_replace(qh, set, oldelem, newelem)
    except failure:
        jump_failure(failure)


@export("qh_setsize")
def qh_setsize(qh: Ref[QhT], set: Set[NoneType]) abi("C") -> Int32:
    try:
        return set_size(qh, set)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_settemp")
def qh_settemp(qh: Ref[QhT], setsize: Int32) abi("C") -> Set[NoneType]:
    try:
        return set_temp[NoneType](qh, setsize)
    except failure:
        jump_failure(failure)
    return None


@export("qh_settempfree")
def qh_settempfree(qh: Ref[QhT], setp: Ref[Set[NoneType]]) abi("C"):
    try:
        set_tempfree(qh, setp[])
    except failure:
        jump_failure(failure)


@export("qh_settempfree_all")
def qh_settempfree_all(qh: Ref[QhT]) abi("C"):
    try:
        set_tempfree_all(qh)
    except failure:
        jump_failure(failure)


@export("qh_settemppop")
def qh_settemppop(qh: Ref[QhT]) abi("C") -> Set[NoneType]:
    try:
        return set_temppop[NoneType](qh)
    except failure:
        jump_failure(failure)
    return None


@export("qh_settemppush")
def qh_settemppush(qh: Ref[QhT], set: Set[NoneType]) abi("C"):
    try:
        set_temppush(qh, set)
    except failure:
        jump_failure(failure)


@export("qh_settruncate")
def qh_settruncate(qh: Ref[QhT], set: Set[NoneType], size: Int32) abi("C"):
    try:
        set_truncate(qh, set, size)
    except failure:
        jump_failure(failure)


@export("qh_setunique")
def qh_setunique(qh: Ref[QhT], setp: Ref[Set[NoneType]], e: Ref[NoneType]) abi("C") -> Int32:
    try:
        return Int32(set_unique(qh, setp[], e))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_setzero")
def qh_setzero(qh: Ref[QhT], set: Set[NoneType], idx: Int32, size: Int32) abi("C"):
    try:
        set_zero(qh, set, idx, size)
    except failure:
        jump_failure(failure)

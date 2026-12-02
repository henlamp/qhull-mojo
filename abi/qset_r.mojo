# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull qset_r.c: the C symbols, bodies in qhull/qhull_set.mojo."""
from qhull_errors import jump_failure
from qhull_set import (set_addnth, set_addsorted, set_append, set_append_set, set_append2ndlast, set_check, set_compact, set_copy, set_del, set_dellast, set_delnth, set_delnthsorted, set_delsorted, set_duplicate, set_endpointer, set_equal, set_equal_except, set_equal_skip, set_free, set_free2, set_freelong, set_in, set_index, set_larger, set_larger_quick, set_last, set_new, set_new_delnthsorted, set_print, set_replace, set_size, set_temp, set_tempfree, set_tempfree_all, set_temppop, set_temppush, set_truncate, set_unique, set_zero)
from qhull import out_at


@export("qh_setaddnth")
def qh_setaddnth(qh: UInt64, setp: UInt64, nth: Int32, newelem: UInt64) abi("C"):
    try:
        set_addnth(qh, out_at[UInt64](setp), nth, newelem)
    except failure:
        jump_failure(failure)


@export("qh_setaddsorted")
def qh_setaddsorted(qh: UInt64, setp: UInt64, newelem: UInt64) abi("C"):
    try:
        set_addsorted(qh, out_at[UInt64](setp), newelem)
    except failure:
        jump_failure(failure)


@export("qh_setappend")
def qh_setappend(qh: UInt64, setp: UInt64, newelem: UInt64) abi("C"):
    try:
        set_append(qh, out_at[UInt64](setp), newelem)
    except failure:
        jump_failure(failure)


@export("qh_setappend_set")
def qh_setappend_set(qh: UInt64, setp: UInt64, set_a: UInt64) abi("C"):
    try:
        set_append_set(qh, out_at[UInt64](setp), set_a)
    except failure:
        jump_failure(failure)


@export("qh_setappend2ndlast")
def qh_setappend2ndlast(qh: UInt64, setp: UInt64, newelem: UInt64) abi("C"):
    try:
        set_append2ndlast(qh, out_at[UInt64](setp), newelem)
    except failure:
        jump_failure(failure)


@export("qh_setcheck")
def qh_setcheck(qh: UInt64, set: UInt64, tname: UInt64, id: UInt32) abi("C"):
    try:
        set_check(qh, set, tname, id)
    except failure:
        jump_failure(failure)


@export("qh_setcompact")
def qh_setcompact(qh: UInt64, set: UInt64) abi("C"):
    try:
        set_compact(qh, set)
    except failure:
        jump_failure(failure)


@export("qh_setcopy")
def qh_setcopy(qh: UInt64, set: UInt64, extra: Int32) abi("C") -> UInt64:
    try:
        return set_copy(qh, set, extra)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_setdel")
def qh_setdel(set: UInt64, oldelem: UInt64) abi("C") -> UInt64:
    return set_del(set, oldelem)


@export("qh_setdellast")
def qh_setdellast(set: UInt64) abi("C") -> UInt64:
    return set_dellast(set)


@export("qh_setdelnth")
def qh_setdelnth(qh: UInt64, set: UInt64, nth: Int32) abi("C") -> UInt64:
    try:
        return set_delnth(qh, set, nth)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_setdelnthsorted")
def qh_setdelnthsorted(qh: UInt64, set: UInt64, nth: Int32) abi("C") -> UInt64:
    try:
        return set_delnthsorted(qh, set, nth)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_setdelsorted")
def qh_setdelsorted(set: UInt64, oldelem: UInt64) abi("C") -> UInt64:
    return set_delsorted(set, oldelem)


@export("qh_setduplicate")
def qh_setduplicate(qh: UInt64, set: UInt64, elemsize: Int32) abi("C") -> UInt64:
    try:
        return set_duplicate(qh, set, elemsize)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_setendpointer")
def qh_setendpointer(set: UInt64) abi("C") -> UInt64:
    return set_endpointer(set)


@export("qh_setequal")
def qh_setequal(set_a: UInt64, set_b: UInt64) abi("C") -> Int32:
    return set_equal(set_a, set_b)


@export("qh_setequal_except")
def qh_setequal_except(set_a: UInt64, skipelem_a: UInt64, set_b: UInt64, skipelem_b: UInt64) abi("C") -> Int32:
    return set_equal_except(set_a, skipelem_a, set_b, skipelem_b)


@export("qh_setequal_skip")
def qh_setequal_skip(set_a: UInt64, skip_a: Int32, set_b: UInt64, skip_b: Int32) abi("C") -> Int32:
    return set_equal_skip(set_a, skip_a, set_b, skip_b)


@export("qh_setfree")
def qh_setfree(qh: UInt64, setp: UInt64) abi("C"):
    try:
        set_free(qh, out_at[UInt64](setp))
    except failure:
        jump_failure(failure)


@export("qh_setfree2")
def qh_setfree2(qh: UInt64, setp: UInt64, elemsize: Int32) abi("C"):
    try:
        set_free2(qh, out_at[UInt64](setp), elemsize)
    except failure:
        jump_failure(failure)


@export("qh_setfreelong")
def qh_setfreelong(qh: UInt64, setp: UInt64) abi("C"):
    try:
        set_freelong(qh, out_at[UInt64](setp))
    except failure:
        jump_failure(failure)


@export("qh_setin")
def qh_setin(set: UInt64, setelem: UInt64) abi("C") -> Int32:
    return set_in(set, setelem)


@export("qh_setindex")
def qh_setindex(set: UInt64, atelem: UInt64) abi("C") -> Int32:
    return set_index(set, atelem)


@export("qh_setlarger")
def qh_setlarger(qh: UInt64, oldsetp: UInt64) abi("C"):
    try:
        set_larger(qh, out_at[UInt64](oldsetp))
    except failure:
        jump_failure(failure)


@export("qh_setlarger_quick")
def qh_setlarger_quick(qh: UInt64, setsize: Int32, newsize: UInt64) abi("C") -> Int32:
    return set_larger_quick(qh, setsize, newsize)


@export("qh_setlast")
def qh_setlast(set: UInt64) abi("C") -> UInt64:
    return set_last(set)


@export("qh_setnew")
def qh_setnew(qh: UInt64, setsize: Int32) abi("C") -> UInt64:
    try:
        return set_new(qh, setsize)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_setnew_delnthsorted")
def qh_setnew_delnthsorted(qh: UInt64, set: UInt64, size: Int32, nth: Int32, prepend: Int32) abi("C") -> UInt64:
    try:
        return set_new_delnthsorted(qh, set, size, nth, prepend)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_setprint")
def qh_setprint(qh: UInt64, fp: UInt64, string: UInt64, set: UInt64) abi("C"):
    try:
        set_print(qh, fp, string, set)
    except failure:
        jump_failure(failure)


@export("qh_setreplace")
def qh_setreplace(qh: UInt64, set: UInt64, oldelem: UInt64, newelem: UInt64) abi("C"):
    try:
        set_replace(qh, set, oldelem, newelem)
    except failure:
        jump_failure(failure)


@export("qh_setsize")
def qh_setsize(qh: UInt64, set: UInt64) abi("C") -> Int32:
    try:
        return set_size(qh, set)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_settemp")
def qh_settemp(qh: UInt64, setsize: Int32) abi("C") -> UInt64:
    try:
        return set_temp(qh, setsize)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_settempfree")
def qh_settempfree(qh: UInt64, setp: UInt64) abi("C"):
    try:
        set_tempfree(qh, out_at[UInt64](setp))
    except failure:
        jump_failure(failure)


@export("qh_settempfree_all")
def qh_settempfree_all(qh: UInt64) abi("C"):
    try:
        set_tempfree_all(qh)
    except failure:
        jump_failure(failure)


@export("qh_settemppop")
def qh_settemppop(qh: UInt64) abi("C") -> UInt64:
    try:
        return set_temppop(qh)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_settemppush")
def qh_settemppush(qh: UInt64, set: UInt64) abi("C"):
    try:
        set_temppush(qh, set)
    except failure:
        jump_failure(failure)


@export("qh_settruncate")
def qh_settruncate(qh: UInt64, set: UInt64, size: Int32) abi("C"):
    try:
        set_truncate(qh, set, size)
    except failure:
        jump_failure(failure)


@export("qh_setunique")
def qh_setunique(qh: UInt64, setp: UInt64, e: UInt64) abi("C") -> Int32:
    try:
        return set_unique(qh, out_at[UInt64](setp), e)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_setzero")
def qh_setzero(qh: UInt64, set: UInt64, idx: Int32, size: Int32) abi("C"):
    try:
        set_zero(qh, set, idx, size)
    except failure:
        jump_failure(failure)

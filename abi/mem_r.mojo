# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull mem_r.c: the C symbols, bodies in qhull/qhull_mem.mojo."""
from qhull_errors import jump_failure
from qhull_mem import (
    mem_alloc, mem_check, mem_free, mem_freeshort, mem_init, mem_initbuffers, mem_setup, mem_size,
    mem_statistics, mem_total,
)
from refs import Ref
from structs import QhT


@export("qh_memalloc")
def qh_memalloc(qh: Ref[QhT], insize: Int32) abi("C") -> Ref[NoneType]:
    try:
        return mem_alloc[NoneType](qh, insize)
    except failure:
        jump_failure(failure)
    return None


@export("qh_memcheck")
def qh_memcheck(qh: Ref[QhT]) abi("C"):
    try:
        mem_check(qh)
    except failure:
        jump_failure(failure)


@export("qh_memfree")
def qh_memfree(qh: Ref[QhT], object: Ref[NoneType], insize: Int32) abi("C"):
    try:
        mem_free(qh, object, insize)
    except failure:
        jump_failure(failure)


@export("qh_memfreeshort")
def qh_memfreeshort(qh: Ref[QhT], curlong: Ref[Int32], totlong: Ref[Int32]) abi("C"):
    mem_freeshort(qh, curlong[], totlong[])


@export("qh_meminit")
def qh_meminit(qh: Ref[QhT], ferr: Ref[NoneType]) abi("C"):
    try:
        mem_init(qh, ferr)
    except failure:
        jump_failure(failure)


@export("qh_meminitbuffers")
def qh_meminitbuffers(
    qh: Ref[QhT], tracelevel: Int32, alignment: Int32, numsizes: Int32, bufsize: Int32, bufinit: Int32
) abi("C"):
    try:
        mem_initbuffers(qh, tracelevel, alignment, numsizes, bufsize, bufinit)
    except failure:
        jump_failure(failure)


@export("qh_memsetup")
def qh_memsetup(qh: Ref[QhT]) abi("C"):
    try:
        mem_setup(qh)
    except failure:
        jump_failure(failure)


@export("qh_memsize")
def qh_memsize(qh: Ref[QhT], size: Int32) abi("C"):
    try:
        mem_size(qh, size)
    except failure:
        jump_failure(failure)


@export("qh_memstatistics")
def qh_memstatistics(qh: Ref[QhT], fp: Ref[NoneType]) abi("C"):
    try:
        mem_statistics(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_memtotal")
def qh_memtotal(
    qh: Ref[QhT], totlong: Ref[Int32], curlong: Ref[Int32], totshort: Ref[Int32], curshort: Ref[Int32],
    maxlong: Ref[Int32], totbuffer: Ref[Int32]
) abi("C"):
    mem_total(qh, totlong, curlong, totshort, curshort, maxlong, totbuffer)

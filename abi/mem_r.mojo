# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull mem_r.c: the C symbols, bodies in qhull/qhull_mem.mojo."""
from qhull_errors import jump_failure
from qhull import out_at
from qhull_mem import (mem_alloc, mem_check, mem_free, mem_freeshort, mem_init, mem_initbuffers, mem_setup,
                       mem_size, mem_statistics, mem_total)


@export("qh_memalloc")
def qh_memalloc(qh: UInt64, insize: Int32) abi("C") -> UInt64:
    try:
        return mem_alloc(qh, insize)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_memcheck")
def qh_memcheck(qh: UInt64) abi("C"):
    try:
        mem_check(qh)
    except failure:
        jump_failure(failure)


@export("qh_memfree")
def qh_memfree(qh: UInt64, object: UInt64, insize: Int32) abi("C"):
    try:
        mem_free(qh, object, insize)
    except failure:
        jump_failure(failure)


@export("qh_memfreeshort")
def qh_memfreeshort(qh: UInt64, curlong: UInt64, totlong: UInt64) abi("C"):
    mem_freeshort(qh, out_at[Int32](curlong), out_at[Int32](totlong))


@export("qh_meminit")
def qh_meminit(qh: UInt64, ferr: UInt64) abi("C"):
    try:
        mem_init(qh, ferr)
    except failure:
        jump_failure(failure)


@export("qh_meminitbuffers")
def qh_meminitbuffers(qh: UInt64, tracelevel: Int32, alignment: Int32, numsizes: Int32, bufsize: Int32,
                      bufinit: Int32) abi("C"):
    try:
        mem_initbuffers(qh, tracelevel, alignment, numsizes, bufsize, bufinit)
    except failure:
        jump_failure(failure)


@export("qh_memsetup")
def qh_memsetup(qh: UInt64) abi("C"):
    try:
        mem_setup(qh)
    except failure:
        jump_failure(failure)


@export("qh_memsize")
def qh_memsize(qh: UInt64, size: Int32) abi("C"):
    try:
        mem_size(qh, size)
    except failure:
        jump_failure(failure)


@export("qh_memstatistics")
def qh_memstatistics(qh: UInt64, fp: UInt64) abi("C"):
    try:
        mem_statistics(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_memtotal")
def qh_memtotal(qh: UInt64, totlong: UInt64, curlong: UInt64, totshort: UInt64, curshort: UInt64,
                maxlong: UInt64, totbuffer: UInt64) abi("C"):
    mem_total(qh, totlong, curlong, totshort, curshort, maxlong, totbuffer)

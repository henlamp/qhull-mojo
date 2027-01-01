# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull stat_r.c: the C symbols, bodies in qhull/qhull_stat.mojo."""
from qhull_errors import jump_failure
from qhull_stat import (
    allstat_a, allstat_b, allstat_c, allstat_d, allstat_e, allstat_e2, allstat_f, allstat_g, allstat_h,
    allstat_i, allstatistics, collectstatistics, initstatistics, newstats, nostatistic, printallstatistics,
    printstatistics, printstatlevel, printstats, stddev,
)
from qhull import maybe_at
from refs import Ref
from structs import QhT


@export("qh_allstatA")
def qh_allstatA(qh: Ref[QhT]) abi("C"):
    allstat_a(qh)


@export("qh_allstatB")
def qh_allstatB(qh: Ref[QhT]) abi("C"):
    allstat_b(qh)


@export("qh_allstatC")
def qh_allstatC(qh: Ref[QhT]) abi("C"):
    allstat_c(qh)


@export("qh_allstatD")
def qh_allstatD(qh: Ref[QhT]) abi("C"):
    allstat_d(qh)


@export("qh_allstatE")
def qh_allstatE(qh: Ref[QhT]) abi("C"):
    allstat_e(qh)


@export("qh_allstatE2")
def qh_allstatE2(qh: Ref[QhT]) abi("C"):
    allstat_e2(qh)


@export("qh_allstatF")
def qh_allstatF(qh: Ref[QhT]) abi("C"):
    allstat_f(qh)


@export("qh_allstatG")
def qh_allstatG(qh: Ref[QhT]) abi("C"):
    allstat_g(qh)


@export("qh_allstatH")
def qh_allstatH(qh: Ref[QhT]) abi("C"):
    allstat_h(qh)


@export("qh_allstatI")
def qh_allstatI(qh: Ref[QhT]) abi("C"):
    allstat_i(qh)


@export("qh_allstatistics")
def qh_allstatistics(qh: Ref[QhT]) abi("C"):
    allstatistics(qh)


@export("qh_collectstatistics")
def qh_collectstatistics(qh: Ref[QhT]) abi("C"):
    try:
        collectstatistics(qh)
    except failure:
        jump_failure(failure)


@export("qh_initstatistics")
def qh_initstatistics(qh: Ref[QhT]) abi("C"):
    initstatistics(qh)


@export("qh_newstats")
def qh_newstats(qh: Ref[QhT], idx: Int32, nextindex: Ref[Int32]) abi("C") -> UInt32:
    return UInt32(newstats(qh, Int(idx), nextindex[]))


@export("qh_nostatistic")
def qh_nostatistic(qh: Ref[QhT], i: Int32) abi("C") -> UInt32:
    return UInt32(nostatistic(qh, Int(i)))


@export("qh_printallstatistics")
def qh_printallstatistics(qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8]) abi("C"):
    try:
        printallstatistics(qh, fp, string)
    except failure:
        jump_failure(failure)


@export("qh_printstatistics")
def qh_printstatistics(qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8]) abi("C"):
    try:
        printstatistics(qh, fp, string)
    except failure:
        jump_failure(failure)


@export("qh_printstatlevel")
def qh_printstatlevel(qh: Ref[QhT], fp: Ref[NoneType], id: Int32) abi("C"):
    try:
        printstatlevel(qh, fp, Int(id))
    except failure:
        jump_failure(failure)


@export("qh_printstats")
def qh_printstats(qh: Ref[QhT], fp: Ref[NoneType], idx: Int32, nextindex: Ref[Int32]) abi("C"):
    try:
        printstats(qh, fp, Int(idx), maybe_at(nextindex))
    except failure:
        jump_failure(failure)


@export("qh_stddev")
def qh_stddev(qh: Ref[QhT], num: Int32, tot: Float64, tot2: Float64, ave: Ref[Float64]) abi("C") -> Float64:
    try:
        return stddev(qh, num, tot, tot2, ave[])
    except failure:
        jump_failure(failure)
    return 0

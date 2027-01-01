# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""C ABI exports for qhull_rbox."""
from qhull_errors import jump_rbox
from build_mode import CALLBACKS
from std.ffi import external_call
from qhull_rbox import out1, out2n, out3n, outcoincident, outcoord, rboxpoints, rboxpoints2, roundi
from refs import Ref
from structs import QhT


@export("qh_rboxpoints")
def qh_rboxpoints(qh: Ref[QhT], command: Ref[UInt8]) abi("C") -> Int32:
    comptime if CALLBACKS:
        return external_call["qhm_compat_rboxpoints", Int32](qh, command)
    else:
        return rboxpoints(qh, command)


@export("qh_rboxpoints2")
def qh_rboxpoints2(qh: Ref[QhT], rbox_command: Ref[UInt8], simplex: Ref[Ref[Float64]]) abi("C"):
    try:
        rboxpoints2(qh, rbox_command, simplex[])
    except failure:
        jump_rbox(qh, failure.code)


@export("qh_roundi")
def qh_roundi(qh: Ref[QhT], a: Float64) abi("C") -> Int32:
    try:
        return roundi(qh, a)
    except failure:
        jump_rbox(qh, failure.code)
    return 0


@export("qh_out1")
def qh_out1(qh: Ref[QhT], a: Float64) abi("C"):
    try:
        out1(qh, a)
    except failure:
        jump_rbox(qh, failure.code)


@export("qh_out2n")
def qh_out2n(qh: Ref[QhT], a: Float64, b: Float64) abi("C"):
    try:
        out2n(qh, a, b)
    except failure:
        jump_rbox(qh, failure.code)


@export("qh_out3n")
def qh_out3n(qh: Ref[QhT], a: Float64, b: Float64, c: Float64) abi("C"):
    try:
        out3n(qh, a, b, c)
    except failure:
        jump_rbox(qh, failure.code)


@export("qh_outcoord")
def qh_outcoord(qh: Ref[QhT], iscdd: Int32, coord: Ref[Float64], dim: Int32) abi("C"):
    try:
        outcoord(qh, Int(iscdd), coord, dim)
    except failure:
        jump_rbox(qh, failure.code)


@export("qh_outcoincident")
def qh_outcoincident(
    qh: Ref[QhT], coincidentpoints: Int32, radius: Float64, iscdd: Int32, coord: Ref[Float64], dim: Int32
) abi("C"):
    try:
        outcoincident(qh, coincidentpoints, radius, Int(iscdd), coord, dim)
    except failure:
        jump_rbox(qh, failure.code)


@export("qh_errexit_rbox")
def qh_errexit_rbox(qh: Ref[QhT], exitcode: Int32) abi("C"):
    jump_rbox(qh, exitcode)

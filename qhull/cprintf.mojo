# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull diagnostics, using the target C library's variadic ABI."""
from std.ffi import external_call, c_int
from qhull_layout import qh_ERRqhull
from qhull_user import errexit_impl
from qhull_errors import QhullFailure, RboxExit
from cstdio import CPtr, cptr, cformat, stderr_file
from refs import Ref
from structs import QhT
from build_mode import CALLBACKS
from callback_printf import callback_print, callback_stderr

def prefix(fp: CPtr, code: Int32, annotated: Bool):
    if annotated:
        _ = external_call["fprintf", c_int, num_fixed_args=2](fp, cformat("[QH%.4d]"), code)
    elif code >= 6000 and code < 8000:
        _ = external_call["fprintf", c_int, num_fixed_args=2](fp, cformat("QH%.4d "), code)

def stderr_before(fp: CPtr, code: Int32):
    if code:
        _ = external_call["fprintf", c_int, num_fixed_args=2](fp, cformat("QH%.4d "), code)

def fprintf_stderr[*types: AnyType](code: Int32, *args: *types):
    comptime if CALLBACKS:
        callback_stderr(code, *args)
    else:
        stderr_before(rebind[CPtr](args[0]), code)
        _ = external_call["fprintf", c_int, num_fixed_args=2](*args)

def print_before(qh: Ref[QhT], fp: CPtr, code: Int32, fmt: CPtr) raises QhullFailure:
    if not Int(fp):
        if not qh:
            fprintf_stderr(6241, stderr_file().address, cformat("qhull internal error (userprintf_r.c): fp and qh not defined for qh_fprintf '%s'\n"), fmt)
            # There is no Qhull state or caller error boundary to update.
            external_call["exit", NoneType](Int32(qh_ERRqhull))
            external_call["abort", NoneType]()
        fprintf_stderr(6028, stderr_file().address, cformat("qhull internal error (userprintf_r.c): fp is 0.  Wrong qh_fprintf was called.\n"))
        qh[].last_errcode = 6028
        errexit_impl(qh, qh_ERRqhull, None, None)
    prefix(fp, code, code < 4000 or qh and qh[].ANNOTATEoutput)

def print_after(qh: Ref[QhT], fp: CPtr, code: Int32):
    if qh:
        if code >= 6000 and code < 7000:
            qh[].last_errcode = code
        if qh[].FLUSHprint:
            _ = external_call["fflush", Int32](UInt64(Int(fp)))

def fprintf[*types: AnyType](qh: Ref[QhT], code: Int32, *args: *types) raises QhullFailure:
    comptime if CALLBACKS:
        callback_print["qh_fprintf"](qh, code, *args)
    else:
        var fp = rebind[CPtr](args[0])
        print_before(qh, fp, code, rebind[CPtr](args[1]))
        _ = external_call["fprintf", c_int, num_fixed_args=2](*args)
        print_after(qh, fp, code)

def rbox_before(fp: CPtr, code: Int32) raises RboxExit:
    if not Int(fp):
        fprintf_stderr(6231, stderr_file().address, cformat("qhull internal error (userprintf_rbox_r.c): fp is 0.  Wrong qh_fprintf_rbox called.\n"))
        raise RboxExit(qh_ERRqhull)
    prefix(fp, code, False)

def fprintf_rbox[*types: AnyType](qh: Ref[QhT], code: Int32, *args: *types) raises RboxExit:
    comptime if CALLBACKS:
        callback_print["qh_fprintf_rbox"](qh, code, *args)
    else:
        rbox_before(rebind[CPtr](args[0]), code)
        _ = external_call["fprintf", c_int, num_fixed_args=2](*args)

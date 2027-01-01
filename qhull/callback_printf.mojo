# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
"""Variadic calls to caller-provided C callbacks in compatibility builds."""
from refs import Ref
from structs import QhT
from std.ffi import external_call
from cstdio import CPtr, cptr

# The compiler cannot prepend fixed parameters to a heterogeneous argument pack.
# Each specialization forwards the original C ABI argument types directly.
def callback_print[symbol: StaticString, *types: AnyType](qh: Ref[QhT], code: Int32, *args: *types):
    comptime assert len(types) >= 2 and len(types) <= 18
    var state = qh.address
    var fp = rebind[CPtr](args[0])
    var fmt = rebind[CPtr](args[1])
    comptime if len(types) == 2:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt)
    elif len(types) == 3:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2])
    elif len(types) == 4:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2], args[3])
    elif len(types) == 5:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2], args[3], args[4])
    elif len(types) == 6:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2], args[3], args[4], args[5])
    elif len(types) == 7:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2], args[3], args[4], args[5], args[6])
    elif len(types) == 8:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2], args[3], args[4], args[5], args[6], args[7])
    elif len(types) == 9:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2], args[3], args[4], args[5], args[6], args[7], args[8])
    elif len(types) == 10:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2], args[3], args[4], args[5], args[6], args[7], args[8], args[9])
    elif len(types) == 11:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2], args[3], args[4], args[5], args[6], args[7], args[8], args[9], args[10])
    elif len(types) == 12:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2], args[3], args[4], args[5], args[6], args[7], args[8], args[9], args[10], args[11])
    elif len(types) == 13:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2], args[3], args[4], args[5], args[6], args[7], args[8], args[9], args[10], args[11], args[12])
    elif len(types) == 14:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2], args[3], args[4], args[5], args[6], args[7], args[8], args[9], args[10], args[11], args[12], args[13])
    elif len(types) == 15:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2], args[3], args[4], args[5], args[6], args[7], args[8], args[9], args[10], args[11], args[12], args[13], args[14])
    elif len(types) == 16:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2], args[3], args[4], args[5], args[6], args[7], args[8], args[9], args[10], args[11], args[12], args[13], args[14], args[15])
    elif len(types) == 17:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2], args[3], args[4], args[5], args[6], args[7], args[8], args[9], args[10], args[11], args[12], args[13], args[14], args[15], args[16])
    elif len(types) == 18:
        external_call[symbol, NoneType, num_fixed_args=4](state, fp, code, fmt, args[2], args[3], args[4], args[5], args[6], args[7], args[8], args[9], args[10], args[11], args[12], args[13], args[14], args[15], args[16], args[17])


def callback_stderr[*types: AnyType](code: Int32, *args: *types):
    comptime assert len(types) >= 2 and len(types) <= 5
    var fmt = rebind[CPtr](args[1])
    comptime if len(types) == 2:
        external_call["qh_fprintf_stderr", NoneType, num_fixed_args=2](code, fmt)
    elif len(types) == 3:
        external_call["qh_fprintf_stderr", NoneType, num_fixed_args=2](code, fmt, args[2])
    elif len(types) == 4:
        external_call["qh_fprintf_stderr", NoneType, num_fixed_args=2](code, fmt, args[2], args[3])
    elif len(types) == 5:
        external_call["qh_fprintf_stderr", NoneType, num_fixed_args=2](code, fmt, args[2], args[3], args[4])

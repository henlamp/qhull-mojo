# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
"""A division that stays behind its test."""
from std.sys import CompilationTarget, inlined_assembly


@inline(.always)
def guarded_div(first: Float64, second: Float64) -> Float64:
    """first / second as one machine instruction, for a division the C reaches only behind a test.

    The optimizer assumes floating-point operations raise nothing and may hoist a plain division
    ahead of its test and select the result afterwards, raising divide-by-zero or invalid where
    the C, which branches, raises nothing. An instruction it cannot see through stays behind the test.
    """
    comptime if CompilationTarget.is_x86():
        return inlined_assembly["vdivsd $2, $1, $0", Float64, constraints="=x,x,x"](first, second)  # AVX target
    else:
        return inlined_assembly["fdiv ${0:d}, ${1:d}, ${2:d}", Float64, constraints="=w,w,w"](first, second)

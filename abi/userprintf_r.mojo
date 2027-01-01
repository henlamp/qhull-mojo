# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""C ABI boundary for the variadic exports."""
from cstdio import cptr
from cprintf import print_before, print_after, stderr_before
from qhull_errors import jump_failure
from refs import Ref
from structs import QhT

@export("qhm_print_before")
def qhm_print_before(qh: Ref[QhT], fp: UInt64, code: Int32, fmt: UInt64) abi("C"):
    try:
        print_before(qh, cptr(fp), code, cptr(fmt))
    except failure:
        jump_failure(failure)

@export("qhm_print_after")
def qhm_print_after(qh: Ref[QhT], fp: UInt64, code: Int32) abi("C"):
    print_after(qh, cptr(fp), code)

@export("qhm_stderr_before")
def qhm_stderr_before(fp: UInt64, code: Int32) abi("C"):
    stderr_before(cptr(fp), code)

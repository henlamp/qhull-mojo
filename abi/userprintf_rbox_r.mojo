# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""C ABI boundary for rbox diagnostics."""
from cstdio import cptr
from cprintf import rbox_before
from qhull_errors import jump_rbox
from refs import Ref
from structs import QhT

@export("qhm_rbox_before")
def qhm_rbox_before(qh: Ref[QhT], fp: UInt64, code: Int32) abi("C"):
    try:
        rbox_before(cptr(fp), code)
    except failure:
        jump_rbox(qh, failure.code)

# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
"""Default allocation callbacks for the optional static compatibility archive."""
from std.ffi import external_call

@export("qhm_default_malloc")
def allocate(size: UInt64) abi("C") -> UInt64:
    return external_call["malloc", UInt64](size)

@export("qhm_default_free")
def deallocate(address: UInt64) abi("C"):
    external_call["free", NoneType](address)

@export("qhm_default_exit")
def exit_process(code: Int32) abi("C"):
    external_call["exit", NoneType](code)

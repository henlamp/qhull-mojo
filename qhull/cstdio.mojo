# Mojo port: henlamp.
# SPDX-License-Identifier: Apache-2.0
"""Access the target libc's process-wide standard streams."""
from std.ffi import external_call
from std.sys import CompilationTarget
from refs import Ref

comptime VERSION: StaticString = "2020.2.r 2023/01/02"
comptime VERSION2: StaticString = "qhull_r 8.1-alpha3 (2020.2.r 2023/01/02)"
comptime CPtr = UInt64
"""A C pointer as a variadic call passes it: the address, 0 for NULL."""

def cptr[T: Intable](value: T) -> CPtr:
    return CPtr(Int(value))

def cformat(text: StaticString) -> CPtr:
    return cptr(Int(text.unsafe_ptr()))

def stream[linux_name: StaticString, mac_name: StaticString]() -> Ref[NoneType]:
    comptime apple = CompilationTarget.is_macos()
    comptime name = mac_name if apple else linux_name
    comptime handle = UInt64(Int64(-2)) if apple else UInt64(0)
    var address = external_call["dlsym", UInt64](handle, UInt64(Int(name.unsafe_ptr())))
    if not address:
        external_call["abort", NoneType]()
    return Ref[Ref[NoneType]](address)[]

def stdin_file() -> Ref[NoneType]:
    return stream["stdin", "__stdinp"]()

def stderr_file() -> Ref[NoneType]:
    return stream["stderr", "__stderrp"]()

# Mojo port: henlamp.
# SPDX-License-Identifier: Apache-2.0
"""Access the target libc's process-wide standard streams."""
from std.ffi import external_call
from std.memory import Pointer
from std.sys import CompilationTarget
from raw import load

comptime VERSION: StaticString = "2020.2.r 2023/01/02"
comptime VERSION2: StaticString = "qhull_r 8.1-alpha3 (2020.2.r 2023/01/02)"
comptime CPtr = Pointer[UInt8, MutUntrackedOrigin]

def cptr[T: Intable](value: T) -> CPtr:
    return CPtr(unsafe_from_address=Int(value))

def cformat(text: StaticString) -> CPtr:
    return cptr(Int(text.unsafe_ptr()))

def stream[linux_name: StaticString, mac_name: StaticString]() -> UInt64:
    comptime apple = CompilationTarget.is_macos()
    comptime name = mac_name if apple else linux_name
    comptime handle = UInt64(Int64(-2)) if apple else UInt64(0)
    var address = external_call["dlsym", UInt64](handle, UInt64(Int(name.unsafe_ptr())))
    if not address:
        external_call["abort", NoneType]()
    return load[UInt64](address)

def stdin_file() -> UInt64:
    return stream["stdin", "__stdinp"]()

def stderr_file() -> UInt64:
    return stream["stderr", "__stderrp"]()

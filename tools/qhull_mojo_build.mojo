# SPDX-FileCopyrightText: 2026 henlamp
# SPDX-License-Identifier: Apache-2.0
"""Compile a consumer against the installed Qhull library."""
from std.collections import ImmSpan, List, Optional
from std.ffi import CStringSpan, c_int, external_call
from std.origin import ImmAnyOrigin
from std.os import setenv
from std.os.path import dirname, join, realpath
from std.sys import CompilationTarget, argv


def executable_prefix() raises -> String:
    comptime if CompilationTarget.is_macos():
        var buffer = List[UInt8](length=4096, fill=0)
        var size = UInt32(len(buffer))
        if (
            external_call["_NSGetExecutablePath", c_int](
                buffer.unsafe_ptr(), Pointer(to=size)
            )
            != 0
        ):
            raise Error("Cannot resolve qhull-mojo-build location")
        var count = 0
        while count < len(buffer) and buffer[count] != 0:
            count += 1
        return dirname(
            dirname(realpath(String(from_utf8=ImmSpan(buffer)[:count])))
        )
    else:
        return dirname(dirname(realpath("/proc/self/exe")))


def execute(var command: List[String]) raises:
    # Keep every argument alive across execvp; no shell expansion.
    var pointers = List[Optional[CStringSpan[ImmAnyOrigin]]](
        length=len(command) + 1, fill={}
    )
    for i in range(len(command)):
        pointers[i] = rebind[CStringSpan[ImmAnyOrigin]](
            command[i].as_c_string_span()
        )
    _ = external_call["execvp", c_int](
        command[0].as_c_string_span(), pointers.unsafe_ptr()
    )
    _ = command^
    raise Error("Unable to execute Mojo compiler")


def build() raises:
    var args = argv()
    var source = String()
    var output = String()
    var prefix = String()
    var modules = String()
    var library = String()
    var compiler = String()
    var i = 1
    while i < len(args):
        var option = args[i]
        if option == "--help" or option == "-h":
            print("Usage: qhull-mojo-build SOURCE -o OUTPUT")
            return
        if option.startswith("-"):
            i += 1
            if i == len(args):
                raise Error("Missing option value: " + option)
            if (option == "-o" or option == "--output") and not output:
                output = args[i]
            elif option == "--prefix" and not prefix:
                prefix = args[i]
            elif option == "--modules" and not modules:
                modules = args[i]
            elif option == "--library" and not library:
                library = args[i]
            elif option == "--compiler" and not compiler:
                compiler = args[i]
            else:
                raise Error("Unknown or repeated option: " + option)
        elif not source:
            source = option
        else:
            raise Error("Expected exactly one source file")
        i += 1
    if not source or not output:
        raise Error("Usage: qhull-mojo-build SOURCE -o OUTPUT")
    if not prefix:
        prefix = executable_prefix()
    if not modules:
        modules = join(prefix, "lib/mojo")
    if not library:
        library = join(prefix, "lib/qhull-mojo")
    if not compiler:
        compiler = join(prefix, "bin/mojo")
    var command: List[String] = [
        compiler,
        "build",
        "--Werror",
        "-I",
        modules,
        source,
        "-o",
        output,
        "-Xlinker",
        "-L" + library,
        "-Xlinker",
        "-lqhull_mojo_r",
        "-Xlinker",
        "-rpath",
        "-Xlinker",
        library,
        "-Xlinker",
        "-rpath",
        "-Xlinker",
        join(prefix, "lib"),
    ]
    comptime if CompilationTarget.is_macos():
        if not setenv("MACOSX_DEPLOYMENT_TARGET", "15.0"):
            raise Error("Cannot set macOS deployment target")
        command.append("--target-triple=arm64-apple-macosx15.0.0")
    else:
        command.append("-Xlinker")
        command.append("--disable-new-dtags")
    execute(command^)


def main():
    try:
        build()
    except e:
        var message = String("qhull-mojo-build: ", e, "\n")
        _ = external_call["write", Int](
            c_int(2), message.as_bytes().unsafe_ptr(), message.byte_length()
        )
        external_call["exit", NoneType](c_int(2))

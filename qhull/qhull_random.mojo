# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Park–Miller random generator and command-line utilities (random_r.c)."""
from std.ffi import external_call
from raw import load, store
from qhull import SetOut, cstr, i32, out_addr, set_i32
from qhull_layout import QH_last_random

comptime RAND_A: Int32 = 16807
comptime RAND_M: Int32 = 2147483647
comptime RAND_Q: Int32 = 127773  # m div a
comptime RAND_R: Int32 = 2836  # m mod a
comptime RANDOM_MAX: Float64 = 2147483646.0  # qh_RANDOMmax

comptime SPACE: UInt8 = 32
comptime QUOTE: UInt8 = 34
comptime BACKSLASH: UInt8 = 92
comptime SLASH: UInt8 = 47


@inline(.always)
def strlen(s: UInt64) -> Int32:
    return Int32(external_call["strlen", UInt64](s))


@inline(.always)
def strchr(s: UInt64, c: UInt8) -> UInt64:
    return external_call["strchr", UInt64](s, Int32(c))


@inline(.always)
def strrchr(s: UInt64, c: UInt8) -> UInt64:
    return external_call["strrchr", UInt64](s, Int32(c))


def argv_to_command(argc: Int32, argv: UInt64, command: UInt64, max_size: Int32) -> Int32:
    """qh_argv_to_command: the options as one space-delimited string; 0 if max_size is too short."""
    store[UInt8](command, 0)
    if argc:
        var argv0 = load[UInt64](argv)
        var s = strrchr(argv0, BACKSLASH)
        if not s:
            s = strrchr(argv0, SLASH)
        if s:
            s += 1
        else:
            s = argv0
        if strlen(s) < max_size:
            _ = external_call["strcpy", UInt64](command, s)
        else:
            return 0
        s = external_call["strstr", UInt64](command, cstr(".EXE"))
        if not s:
            s = external_call["strstr", UInt64](command, cstr(".exe"))
        if s:
            store[UInt8](s, 0)
    for i in range(1, Int(argc)):
        var s = load[UInt64](argv + UInt64(i * 8))
        var remaining = max_size - strlen(command) - strlen(s) - 2
        if not load[UInt8](s) or strchr(s, SPACE):
            var t = command + UInt64(Int(strlen(command)))
            remaining -= 2
            if remaining < 0:
                return 0
            store[UInt8](t, SPACE)
            store[UInt8](t + 1, QUOTE)
            t += 2
            while load[UInt8](s):
                if load[UInt8](s) == QUOTE:
                    remaining -= 1
                    if remaining < 0:
                        return 0
                    store[UInt8](t, BACKSLASH)
                    t += 1
                store[UInt8](t, load[UInt8](s))
                t += 1
                s += 1
            store[UInt8](t, QUOTE)
            store[UInt8](t + 1, 0)
        elif remaining < 0:
            return 0
        else:
            _ = external_call["strcat", UInt64](command, cstr(" "))
            _ = external_call["strcat", UInt64](command, s)
    return 1


def argv_to_command_size(argc: Int32, argv: UInt64) -> Int32:
    """qh_argv_to_command_size: the size to allocate for qh_argv_to_command."""
    var count = Int32(1)
    for i in range(Int(argc)):
        var arg = load[UInt64](argv + UInt64(i * 8))
        count += strlen(arg) + 1
        if i > 0 and strchr(arg, SPACE):
            count += 2
            var s = arg
            while load[UInt8](s):
                if load[UInt8](s) == QUOTE:
                    count += 1
                s += 1
    return count


def rand(qh: UInt64) -> Int32:
    """qh_rand: the next number of the minimal standard generator, 1 .. 2^31 - 2."""
    var seed = i32(qh, QH_last_random)
    var hi = seed // RAND_Q  # seed > 0: C division
    var lo = seed % RAND_Q
    var test = RAND_A * lo - RAND_R * hi
    if test > 0:
        seed = test
    else:
        seed = test + RAND_M
    set_i32(qh, QH_last_random, seed)
    return seed


@inline(.always)
def random_int(qh: UInt64) -> Float64:
    return Float64(rand(qh))


def srand(qh: UInt64, seed: Int32):
    """qh_srand: seeds qh_rand (0 and 2^31 - 1 excluded)."""
    if seed < 1:
        set_i32(qh, QH_last_random, 1)
    elif seed >= RAND_M:
        set_i32(qh, QH_last_random, RAND_M - 1)
    else:
        set_i32(qh, QH_last_random, seed)


def randomfactor(qh: UInt64, scale: Float64, offset: Float64) -> Float64:
    var randr = random_int(qh)
    return randr * scale + offset


def randommatrix(qh: UInt64, buffer: UInt64, dim: Int32, rows: UInt64):
    """qh_randommatrix: a random dim x dim matrix in [-1, 1] in buffer, rows[i] its rows, rows[dim] the
    scratch row behind them."""
    var coord = buffer
    var rowi = rows
    for _ in range(Int(dim)):
        store[UInt64](rowi, coord)
        rowi += 8
        for _ in range(Int(dim)):
            var realr = Float64(rand(qh))
            store[Float64](coord, 2.0 * realr / (RANDOM_MAX + 1) - 1.0)
            coord += 8
    store[UInt64](rowi, coord)


@inline(.always)
def unskip_space(s: UInt64, endp: SetOut):
    """if (s < *endp && (*endp)[-1] == ' ') (*endp)--."""
    var end = endp[]
    if s < end and load[UInt8](end - 1) == SPACE:
        endp[] = end - 1


def strtod(s: UInt64, endp: SetOut) -> Float64:
    """qh_strtod: strtod without skipping a trailing space."""
    var result = external_call["strtod", Float64](s, out_addr(endp))
    unskip_space(s, endp)
    return result


def strtol(s: UInt64, endp: SetOut) -> Int32:
    """qh_strtol: (int)strtol(s, endp, 10) without skipping a trailing space."""
    var result = Int32(external_call["strtol", Int64](s, out_addr(endp), Int32(10)))
    unskip_space(s, endp)
    return result

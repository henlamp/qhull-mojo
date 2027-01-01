# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Park–Miller random generator and command-line utilities (random_r.c)."""
from std.ffi import external_call
from qhull import cstr
from refs import Ref
from structs import QhT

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
def strlen(s: Ref[UInt8]) -> Int32:
    return Int32(external_call["strlen", UInt64](s))


@inline(.always)
def strchr(s: Ref[UInt8], c: UInt8) -> Ref[UInt8]:
    return external_call["strchr", Ref[UInt8]](s, Int32(c))


@inline(.always)
def strrchr(s: Ref[UInt8], c: UInt8) -> Ref[UInt8]:
    return external_call["strrchr", Ref[UInt8]](s, Int32(c))


def argv_to_command(argc: Int32, argv: Ref[Ref[UInt8]], command: Ref[UInt8], max_size: Int32) -> Int32:
    """qh_argv_to_command: the options as one space-delimited string; 0 if max_size is too short."""
    command[] = 0
    if argc:
        var argv0 = argv[]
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
        s = external_call["strstr", Ref[UInt8]](command, cstr(".EXE"))
        if not s:
            s = external_call["strstr", Ref[UInt8]](command, cstr(".exe"))
        if s:
            s[] = 0
    for i in range(1, Int(argc)):
        var s = argv[i]
        var remaining = max_size - strlen(command) - strlen(s) - 2
        if not s[] or strchr(s, SPACE):
            var t = command + Int(strlen(command))
            remaining -= 2
            if remaining < 0:
                return 0
            t[] = SPACE
            t[1] = QUOTE
            t += 2
            while s[]:
                if s[] == QUOTE:
                    remaining -= 1
                    if remaining < 0:
                        return 0
                    t[] = BACKSLASH
                    t += 1
                t[] = s[]
                t += 1
                s += 1
            t[] = QUOTE
            t[1] = 0
        elif remaining < 0:
            return 0
        else:
            _ = external_call["strcat", UInt64](command, cstr(" "))
            _ = external_call["strcat", UInt64](command, s)
    return 1


def argv_to_command_size(argc: Int32, argv: Ref[Ref[UInt8]]) -> Int32:
    """qh_argv_to_command_size: the size to allocate for qh_argv_to_command."""
    var count = Int32(1)
    for i in range(Int(argc)):
        var arg = argv[i]
        count += strlen(arg) + 1
        if i > 0 and strchr(arg, SPACE):
            count += 2
            var s = arg
            while s[]:
                if s[] == QUOTE:
                    count += 1
                s += 1
    return count


def rand(qh: Ref[QhT]) -> Int32:
    """qh_rand: the next number of the minimal standard generator, 1 .. 2^31 - 2."""
    var seed = qh[].last_random
    var hi = seed // RAND_Q  # seed > 0: C division
    var lo = seed % RAND_Q
    var test = RAND_A * lo - RAND_R * hi
    if test > 0:
        seed = test
    else:
        seed = test + RAND_M
    qh[].last_random = seed
    return seed


@inline(.always)
def random_int(qh: Ref[QhT]) -> Float64:
    return Float64(rand(qh))


def srand(qh: Ref[QhT], seed: Int32):
    """qh_srand: seeds qh_rand (0 and 2^31 - 1 excluded)."""
    if seed < 1:
        qh[].last_random = 1
    elif seed >= RAND_M:
        qh[].last_random = RAND_M - 1
    else:
        qh[].last_random = seed


def randomfactor(qh: Ref[QhT], scale: Float64, offset: Float64) -> Float64:
    var randr = random_int(qh)
    return randr * scale + offset


def randommatrix(qh: Ref[QhT], buffer: Ref[Float64], dim: Int32, rows: Ref[Ref[Float64]]):
    """qh_randommatrix: a random dim x dim matrix in [-1, 1] in buffer, rows[i] its rows, rows[dim] the
    scratch row behind them."""
    var coord = buffer
    var rowi = rows
    for _ in range(Int(dim)):
        rowi[] = coord
        rowi += 1
        for _ in range(Int(dim)):
            var realr = Float64(rand(qh))
            coord[] = 2.0 * realr / (RANDOM_MAX + 1) - 1.0
            coord += 1
    rowi[] = coord


@inline(.always)
def unskip_space(s: Ref[UInt8], mut endp: Ref[UInt8]):
    """if (s < *endp && (*endp)[-1] == ' ') (*endp)--."""
    var end = endp
    if s.address < end.address and (end - 1)[] == SPACE:
        endp = end - 1


def strtod(s: Ref[UInt8], mut endp: Ref[UInt8]) -> Float64:
    """qh_strtod: strtod without skipping a trailing space."""
    var result = external_call["strtod", Float64](s, Pointer(to=endp))
    unskip_space(s, endp)
    return result


def strtol(s: Ref[UInt8], mut endp: Ref[UInt8]) -> Int32:
    """qh_strtol: (int)strtol(s, endp, 10) without skipping a trailing space."""
    var result = Int32(external_call["strtol", Int64](s, Pointer(to=endp), Int32(10)))
    unskip_space(s, endp)
    return result

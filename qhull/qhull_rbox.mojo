# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull's test point generator from rboxlib_r.c.

Native errors unwind to rboxpoints, which owns simplex cleanup.
"""
from std.collections import Array
from std.ffi import external_call
from std.memory import Pointer
from std.math import sqrt
from raw import load, store
from qhull_errors import RboxExit
from cstdio import cptr, cformat
from cprintf import fprintf_rbox
from qhull import RealOut, SetOut, cstr, f64, fprintf_stderr, i32, out_addr, out_at, out_ptr, set_f64, set_i32, qh_malloc, qh_free
from qhull_layout import QH_rbox_isinteger, QH_rbox_out_offset, qh_DEFAULTbox, qh_ERRinput, qh_ERRmem, qh_ERRqhull
from qhull_geom import REAL_1, ferr
from qhull_global import ch, isdigit, isspace, strtod_s, strtod_t, strtol_s
from qhull_io import fout
from qhull_random import RANDOM_MAX, rand, random_int, srand, strchr, strlen
from qhull_stat import INT_MAX, INT_MIN

comptime MAXdim = 200
comptime PI = 3.1415926535897932384
comptime DEFAULTzbox = 1e6  # qh_DEFAULTzbox
comptime REAL_2n = "%6.16g %6.16g\n"  # qh_REAL_2n (REALfloat 0)
comptime REAL_3n = "%6.16g %6.16g %6.16g\n"  # qh_REAL_3n
comptime COMMAND_SIZE = 250  # char command[250]
comptime SEEDBUF_SIZE = 50  # char seedbuf[50]


@inline(.always)
def is_(c: UInt8, text: StaticString) -> Bool:
    return c == text.unsafe_ptr()[unsafe_offset=0]


def errexit_rbox(qh: UInt64, exitcode: Int32) raises RboxExit:
    raise RboxExit(exitcode)


@inline(.always)
def isinteger(qh: UInt64) -> Bool:
    return i32(qh, QH_rbox_isinteger) != 0


@inline(.always)
def out_offset(qh: UInt64) -> Float64:
    return f64(qh, QH_rbox_out_offset)


@inline(.always)
def libm[name: StaticString](a: Float64) -> Float64:
    return external_call[name, Float64](a)


def append_seed(command: UInt64, seedbuf: UInt64, seed: Int32):
    """snprintf(seedbuf, sizeof(seedbuf), " t%d", seed); strncat(command, seedbuf, sizeof(command) - strlen(command) - 1)."""
    _ = external_call["snprintf", Int32, num_fixed_args=3](cptr(seedbuf), UInt64(SEEDBUF_SIZE), cformat(" t%d"), seed)
    _ = external_call["strncat", UInt64](command, seedbuf, UInt64(COMMAND_SIZE - Int(strlen(command)) - 1))


def rboxpoints(qh: UInt64, command: UInt64) -> Int32:
    var simplex: UInt64 = 0
    var code: Int32 = 0
    try:
        rboxpoints2(qh, command, out_at[UInt64](UInt64(Int(Pointer(to=simplex)))))
    except failure:
        code = failure.code
    if simplex:
        qh_free(simplex)
    return code


def rboxpoints2(qh: UInt64, rbox_command: UInt64, simplex: SetOut) raises RboxExit:
    """qh_rboxpoints2: generate the points of rbox_command to qh.fout; *simplex is qh_malloc'd for 'x'/'y'."""
    var i: Int32
    var j: Int32
    var k: Int32
    var gendim: Int32
    var coincidentcount: Int32 = 0
    var coincidenttotal: Int32 = 0
    var coincidentpoints: Int32 = 0
    var cubesize: Int32
    var diamondsize: Int32
    var seed: Int32 = 0
    var count: Int32
    var apex: Int32
    var dim: Int32 = 3
    var numpoints: Int32 = 0
    var totpoints: Int32
    var addpoints: Int32 = 0
    var issphere = 0
    var isaxis = 0
    var iscdd = 0
    var islens = 0
    var isregular = 0
    var iswidth = 0
    var addcube = 0
    var isgap = 0
    var isspiral = 0
    var NOcommand = 0
    var adddiamond = 0
    var israndom = 0
    var istime = 0
    var isbox = 0
    var issimplex = 0
    var issimplex2 = 0
    var ismesh = 0
    var width = 0.0
    var gap = 0.0
    var radius = 0.0
    var coincidentradius = 0.0
    var coord = Array[Float64, MAXdim](fill=0.0)
    var offset: Float64
    var meshm = 3.0
    var meshn = 4.0
    var meshr = 5.0
    var simplexp: UInt64
    var nthroot: Int32
    var mult = Array[Int32, MAXdim](fill=0)
    var norm: Float64
    var factor: Float64
    var randr: Float64
    var rangap: Float64
    var tempr: Float64
    var lensangle = 0.0
    var lensbase = 1.0
    var anglediff: Float64
    var angle: Float64
    var x: Float64
    var y: Float64
    var cube = 0.0
    var diamond = 0.0
    var box = qh_DEFAULTbox
    var randmax = RANDOM_MAX
    var commandbuf = Array[UInt8, COMMAND_SIZE](fill=0)
    var seedbuf = Array[UInt8, SEEDBUF_SIZE](fill=0)
    var command = UInt64(Int(commandbuf.unsafe_ptr()))
    var s = command
    var t: UInt64
    var first_point: UInt64 = 0
    var timedata = Array[Int64, 1](fill=0)

    store[UInt8](command, 0)
    _ = external_call["strncat", UInt64](command, rbox_command,
                                         UInt64(COMMAND_SIZE - SEEDBUF_SIZE - Int(strlen(command)) - 1))
    while ch(s) and not isspace(ch(s)):
        s += 1
    while ch(s):
        while ch(s) and isspace(ch(s)):
            s += 1
        if is_(ch(s), "-"):
            s += 1
        if not ch(s):
            break
        if isdigit(ch(s)):
            numpoints = strtol_s(s)
            continue
        var flagc = ch(s)
        s += 1
        if is_(flagc, "c"):
            addcube = 1
            t = s
            while isspace(ch(t)):
                t += 1
            if is_(ch(t), "G"):
                t += 1
                cube = strtod_t(t, s)
        elif is_(flagc, "d"):
            adddiamond = 1
            t = s
            while isspace(ch(t)):
                t += 1
            if is_(ch(t), "G"):
                t += 1
                diamond = strtod_t(t, s)
        elif is_(flagc, "h"):
            iscdd = 1
        elif is_(flagc, "l"):
            isspiral = 1
        elif is_(flagc, "n"):
            NOcommand = 1
        elif is_(flagc, "r"):
            isregular = 1
        elif is_(flagc, "s"):
            issphere = 1
        elif is_(flagc, "t"):
            istime = 1
            if isdigit(ch(s)):
                seed = strtol_s(s)
                israndom = 0
            else:
                israndom = 1
        elif is_(flagc, "x"):
            issimplex = 1
        elif is_(flagc, "y"):
            issimplex2 = 1
        elif is_(flagc, "z"):
            set_i32(qh, QH_rbox_isinteger, 1)
        elif is_(flagc, "B"):
            box = strtod_s(s)
            isbox = 1
        elif is_(flagc, "C"):
            if ch(s):
                coincidentpoints = strtol_s(s)
            if is_(ch(s), ","):
                s += 1
                coincidentradius = strtod_s(s)
            if is_(ch(s), ","):
                s += 1
                coincidenttotal = strtol_s(s)
            if ch(s) and not isspace(ch(s)):
                fprintf_rbox(qh, 7080, cptr(ferr(qh)), cformat("rbox error: arguments for 'Cn,r,m' are not 'int', 'float', and 'int'.  Remaining string is '%s'\n"), cptr(s))
                errexit_rbox(qh, qh_ERRinput)
            if coincidentpoints == 0:
                fprintf_rbox(qh, 6268, cptr(ferr(qh)), cformat("rbox error: missing arguments for 'Cn,r,m' where n is the number of coincident points, r is the radius (default 0.0), and m is the number of points\n"))
                errexit_rbox(qh, qh_ERRinput)
            if coincidentpoints < 0 or coincidenttotal < 0 or coincidentradius < 0.0:
                fprintf_rbox(qh, 6269, cptr(ferr(qh)), cformat("rbox error: negative arguments for 'Cn,m,r' where n (%d) is the number of coincident points, m (%d) is the number of points, and r (%.2g) is the radius (default 0.0)\n"), Int32(coincidentpoints), Int32(coincidenttotal), Float64(coincidentradius))
                errexit_rbox(qh, qh_ERRinput)
        elif is_(flagc, "D"):
            dim = strtol_s(s)
            if dim < 1 or dim > MAXdim:
                fprintf_rbox(qh, 6189, cptr(ferr(qh)), cformat("rbox error: dimension, D%d, out of bounds (>=%d or <=0)\n"), Int32(dim), Int32(MAXdim))
                errexit_rbox(qh, qh_ERRinput)
        elif is_(flagc, "G"):
            if isdigit(ch(s)):
                gap = strtod_s(s)
            else:
                gap = 0.5
            isgap = 1
        elif is_(flagc, "L"):
            if isdigit(ch(s)):
                radius = strtod_s(s)
            else:
                radius = 10
            islens = 1
        elif is_(flagc, "M"):
            ismesh = 1
            if ch(s):
                meshn = strtod_s(s)
            if is_(ch(s), ","):
                s += 1
                meshm = strtod_s(s)
            else:
                meshm = 0.0
            if is_(ch(s), ","):
                s += 1
                meshr = strtod_s(s)
            else:
                meshr = sqrt(meshn * meshn + meshm * meshm)
            if ch(s) and not isspace(ch(s)):
                fprintf_rbox(qh, 7069, cptr(ferr(qh)), cformat("rbox warning: assuming 'M3,4,5' since mesh args are not integers or reals\n"))
                meshn = 3.0
                meshm = 4.0
                meshr = 5.0
        elif is_(flagc, "O"):
            set_f64(qh, QH_rbox_out_offset, strtod_s(s))
        elif is_(flagc, "P"):
            if not first_point:
                first_point = s - 1
            addpoints += 1
            while ch(s) and not isspace(ch(s)):
                s += 1
        elif is_(flagc, "W"):
            width = strtod_s(s)
            iswidth = 1
        elif is_(flagc, "Z"):
            if isdigit(ch(s)):
                radius = strtod_s(s)
            else:
                radius = 1.0
            isaxis = 1
        else:
            fprintf_rbox(qh, 6352, cptr(ferr(qh)), cformat("rbox error: unknown flag at '%s'.\nExecute 'rbox' without arguments for documentation.\n"), cptr(s - 1))
            errexit_rbox(qh, qh_ERRinput)
        if ch(s) and not isspace(ch(s)):
            fprintf_rbox(qh, 6353, cptr(ferr(qh)), cformat("rbox error: missing space between flags at %s.\n"), cptr(s))
            errexit_rbox(qh, qh_ERRinput)
    if isinteger(qh) and not isbox:
        box = DEFAULTzbox
    if addcube:
        tempr = libm["floor"](external_call["ldexp", Float64](1.0, dim) + 0.5)
        cubesize = Int32(tempr)
        if cube == 0.0:
            cube = box
    else:
        cubesize = 0
    if adddiamond:
        diamondsize = 2 * dim
        if diamond == 0.0:
            diamond = box
    else:
        diamondsize = 0
    if islens:
        if isaxis:
            fprintf_rbox(qh, 6190, cptr(ferr(qh)), cformat("rbox error: can not combine 'Ln' with 'Zn'\n"))
            errexit_rbox(qh, qh_ERRinput)
        if radius <= 1.0:
            fprintf_rbox(qh, 6191, cptr(ferr(qh)), cformat("rbox error: lens radius %.2g should be greater than 1.0\n"), Float64(radius))
            errexit_rbox(qh, qh_ERRinput)
        lensangle = libm["asin"](1.0 / radius)
        lensbase = radius * libm["cos"](lensangle)
    if not numpoints:
        if issimplex2:
            pass
        elif isregular + issimplex + islens + issphere + isaxis + isspiral + iswidth + ismesh:
            fprintf_rbox(qh, 6192, cptr(ferr(qh)), cformat("rbox error: missing count\n"))
            errexit_rbox(qh, qh_ERRinput)
        elif adddiamond + addcube + Int(addpoints):
            pass
        else:
            numpoints = 50
            issphere = 1
    if (issimplex + islens + isspiral + ismesh > 1) or (issimplex + issphere + isspiral + ismesh > 1):
        fprintf_rbox(qh, 6193, cptr(ferr(qh)), cformat("rbox error: can only specify one of 'l', 's', 'x', 'Ln', or 'Mn,m,r' ('Ln s' is ok).\n"))
        errexit_rbox(qh, qh_ERRinput)
    if coincidentpoints > 0 and (numpoints == 0 or coincidenttotal > numpoints):
        fprintf_rbox(qh, 6270, cptr(ferr(qh)), cformat("rbox error: 'Cn,r,m' requested n coincident points for each of m points.  Either there is no points or m (%d) is greater than the number of points (%d).\n"), Int32(coincidenttotal), Int32(numpoints))
        errexit_rbox(qh, qh_ERRinput)
    if coincidentpoints > 0 and isregular:
        fprintf_rbox(qh, 6423, cptr(ferr(qh)), cformat("rbox error: 'Cn,r,m' is not implemented for regular points ('r')\n"))
        errexit_rbox(qh, qh_ERRinput)

    if coincidenttotal == 0:
        coincidenttotal = numpoints

    if issimplex or ismesh:
        totpoints = numpoints
    elif issimplex2:
        totpoints = numpoints + dim + 1
    elif isregular:
        totpoints = numpoints
        if dim == 2:
            if islens:
                totpoints += numpoints - 2
        elif dim == 3:
            if islens:
                totpoints += 2 * numpoints
            elif isgap:
                totpoints += 1 + numpoints
            else:
                totpoints += 2
    else:
        totpoints = numpoints + Int32(isaxis)
    totpoints += cubesize + diamondsize + addpoints
    totpoints += coincidentpoints * coincidenttotal

    if istime == 0:
        s = command
        while ch(s):
            if issimplex2 and is_(ch(s), "y"):
                i = Int32(ch(cstr("x")))
            else:
                i = Int32(load[Int8](s))  # char is signed
            seed = 11 * seed + i
            s += 1
    elif israndom:
        seed = Int32(external_call["time", Int64](timedata.unsafe_ptr()))
        append_seed(command, UInt64(Int(seedbuf.unsafe_ptr())), seed)
        t = external_call["strstr", UInt64](command, cstr(" t "))
        if t:
            # strcpy(t+1, t+3): the strings overlap, so the bytes move with memmove
            _ = external_call["memmove", UInt64](t + 1, t + 3, UInt64(Int(strlen(t + 3)) + 1))
    srand(qh, seed)  # qh_RANDOMseed_
    if iscdd:
        var integer_or_real = cstr("integer") if isinteger(qh) else cstr("real")
        fprintf_rbox(qh, 9391, cptr(fout(qh)), cformat("%s\nbegin\n        %d %d %s\n"), cptr(Int64(cstr("")) if NOcommand else Int64(command)), Int32(totpoints), Int32(dim + 1), cptr(integer_or_real))
    elif NOcommand:
        fprintf_rbox(qh, 9392, cptr(fout(qh)), cformat("%d\n%d\n"), Int32(dim), Int32(totpoints))
    else:
        fprintf_rbox(qh, 9393, cptr(fout(qh)), cformat("%d %s\n%d\n"), Int32(dim), cptr(command), Int32(totpoints))

    # ============= explicit points ===============
    s = first_point
    if s:
        while s and ch(s):
            count = 0
            if iscdd:
                out1(qh, 1.0)
            while True:
                s += 1
                if not ch(s):
                    break
                out1(qh, strtod_s(s))
                count += 1
                if isspace(ch(s)) or not ch(s):
                    break
                if not is_(ch(s), ","):
                    fprintf_rbox(qh, 6194, cptr(ferr(qh)), cformat("rbox error: missing comma after coordinate in %s\n\n"), cptr(s))
                    errexit_rbox(qh, qh_ERRinput)
            if count < dim:
                k = dim - count
                while k:
                    k -= 1
                    out1(qh, 0.0)
            elif count > dim:
                fprintf_rbox(qh, 6195, cptr(ferr(qh)), cformat("rbox error: %d coordinates instead of %d coordinates in %s\n\n"), Int32(count), Int32(dim), cptr(s))
                errexit_rbox(qh, qh_ERRinput)
            fprintf_rbox(qh, 9394, cptr(fout(qh)), cformat("\n"))
            while True:
                s = strchr(s, UInt8(ord("P")))
                if not s:
                    break
                if isspace(ch(s - 1)):
                    break

    # ============= simplex distribution ===============
    if issimplex + issimplex2:
        var mem = qh_malloc(UInt64(Int(dim) * Int(dim + 1) * 8))
        simplex[] = mem
        if not mem:
            fprintf_rbox(qh, 6196, cptr(ferr(qh)), cformat("rbox error: insufficient memory for simplex\n"))
            errexit_rbox(qh, qh_ERRmem)
        simplexp = simplex[]
        if isregular:
            for ii in range(Int(dim)):
                for kk in range(Int(dim)):
                    store[Float64](simplexp, 1.0 if ii == kk else 0.0)
                    simplexp += 8
            for _ in range(Int(dim)):
                store[Float64](simplexp, -1.0)
                simplexp += 8
        else:
            for _ in range(Int(dim) + 1):
                for _ in range(Int(dim)):
                    randr = random_int(qh)
                    store[Float64](simplexp, 2.0 * randr / randmax - 1.0)
                    simplexp += 8
        if issimplex2:
            simplexp = simplex[]
            for _ in range(Int(dim) + 1):
                if iscdd:
                    out1(qh, 1.0)
                for _ in range(Int(dim)):
                    out1(qh, load[Float64](simplexp) * box)
                    simplexp += 8
                fprintf_rbox(qh, 9395, cptr(fout(qh)), cformat("\n"))
        for _ in range(Int(numpoints)):
            if iswidth:
                apex = rand(qh) % (dim + 1)
            else:
                apex = -1
            for kk in range(Int(dim)):
                coord[kk] = 0.0
            norm = 0.0
            for ii in range(Int(dim) + 1):
                randr = random_int(qh)
                factor = randr / randmax
                if Int32(ii) == apex:
                    factor *= width
                norm += factor
                for kk in range(Int(dim)):
                    simplexp = simplex[] + UInt64((ii * Int(dim) + kk) * 8)
                    coord[kk] += factor * load[Float64](simplexp)
            for kk in range(Int(dim)):
                coord[kk] *= box / norm
            outcoord(qh, iscdd, out_ptr(coord), dim)
            if coincidentcount < coincidenttotal:
                coincidentcount += 1
                outcoincident(qh, Int32(coincidentpoints), coincidentradius, iscdd, out_ptr(coord), dim)
            else:
                coincidentcount += 1
        isregular = 0  # continue with isbox
        numpoints = 0

    # ============= mesh distribution ===============
    if ismesh:
        nthroot = Int32(external_call["pow", Float64](Float64(numpoints), 1.0 / Float64(dim)) + 0.99999)
        k = dim
        while k:
            k -= 1
            mult[Int(k)] = 0
        for _ in range(Int(numpoints)):
            for kk in range(Int(dim)):
                if kk == 0:
                    coord[kk] = Float64(mult[0]) * meshn + Float64(mult[1]) * (-meshm)
                elif kk == 1:
                    coord[kk] = Float64(mult[0]) * meshm + Float64(mult[1]) * meshn
                else:
                    coord[kk] = Float64(mult[kk]) * meshr
            outcoord(qh, iscdd, out_ptr(coord), dim)
            if coincidentcount < coincidenttotal:
                coincidentcount += 1
                outcoincident(qh, coincidentpoints, coincidentradius, iscdd, out_ptr(coord), dim)
            else:
                coincidentcount += 1
            for kk in range(Int(dim)):
                mult[kk] += 1
                if mult[kk] < nthroot:
                    break
                mult[kk] = 0

    # ============= regular points for 's' ===============
    elif isregular and not islens:
        if dim != 2 and dim != 3:
            fprintf_rbox(qh, 6197, cptr(ferr(qh)), cformat("rbox error: regular points can be used only in 2-d and 3-d\n\n"))
            errexit_rbox(qh, qh_ERRinput)
        if not isaxis or radius == 0.0:
            _ = 1  # C: isaxis= 1 (never read again)
            radius = 1.0
        if dim == 3:
            if iscdd:
                out1(qh, 1.0)
            out3n(qh, 0.0, 0.0, -box)
            if not isgap:
                if iscdd:
                    out1(qh, 1.0)
                out3n(qh, 0.0, 0.0, box)
        angle = 0.0
        anglediff = 2.0 * PI / Float64(numpoints)
        for _ in range(Int(numpoints)):
            angle += anglediff
            x = radius * libm["cos"](angle)
            y = radius * libm["sin"](angle)
            if dim == 2:
                if iscdd:
                    out1(qh, 1.0)
                out2n(qh, x * box, y * box)
            else:
                norm = sqrt(1.0 + x * x + y * y)
                if iscdd:
                    out1(qh, 1.0)
                out3n(qh, box * x / norm, box * y / norm, box / norm)
                if isgap:
                    x *= 1 - gap
                    y *= 1 - gap
                    norm = sqrt(1.0 + x * x + y * y)
                    if iscdd:
                        out1(qh, 1.0)
                    out3n(qh, box * x / norm, box * y / norm, box / norm)

    # ============= regular points for 'r Ln D2' ===============
    elif isregular and islens and dim == 2:
        var cos_0: Float64
        angle = lensangle
        anglediff = 2 * lensangle / Float64(numpoints - 1)
        cos_0 = libm["cos"](lensangle)
        i = 0
        while i < numpoints:
            x = radius * libm["sin"](angle)
            y = radius * (libm["cos"](angle) - cos_0)
            if iscdd:
                out1(qh, 1.0)
            out2n(qh, x * box, y * box)
            if i != 0 and i != numpoints - 1:
                if iscdd:
                    out1(qh, 1.0)
                out2n(qh, x * box, -y * box)
            i += 1
            angle -= anglediff

    # ============= regular points for 'r Ln D3' ===============
    elif isregular and islens and dim != 2:
        if dim != 3:
            fprintf_rbox(qh, 6198, cptr(ferr(qh)), cformat("rbox error: regular points can be used only in 2-d and 3-d\n\n"))
            errexit_rbox(qh, qh_ERRinput)
        angle = 0.0
        anglediff = 2 * PI / Float64(numpoints)
        if not isgap:
            _ = 1  # C: isgap= 1 (never read again)
            gap = 0.5
        offset = sqrt(radius * radius - (1 - gap) * (1 - gap)) - lensbase
        for _ in range(Int(numpoints)):
            x = libm["cos"](angle)
            y = libm["sin"](angle)
            if iscdd:
                out1(qh, 1.0)
            out3n(qh, box * x, box * y, 0.0)
            x *= 1 - gap
            y *= 1 - gap
            if iscdd:
                out1(qh, 1.0)
            out3n(qh, box * x, box * y, box * offset)
            if iscdd:
                out1(qh, 1.0)
            out3n(qh, box * x, box * y, -box * offset)
            angle += anglediff

    # ============= apex of 'Zn' distribution + gendim ===============
    else:
        if isaxis:
            gendim = dim - 1
            if iscdd:
                out1(qh, 1.0)
            for _ in range(Int(gendim)):
                out1(qh, 0.0)
            out1(qh, -box)
            fprintf_rbox(qh, 9398, cptr(fout(qh)), cformat("\n"))
        elif islens:
            gendim = dim - 1
        else:
            gendim = dim
        # ============= generate random point in unit cube ===============
        for ii in range(Int(numpoints)):
            norm = 0.0
            for jj in range(Int(gendim)):
                randr = random_int(qh)
                coord[jj] = 2.0 * randr / randmax - 1.0
                norm += coord[jj] * coord[jj]
            norm = sqrt(norm)
            # ============= dim-1 point of 'Zn' distribution ==========
            if isaxis:
                if not isgap:
                    isgap = 1
                    gap = 1.0
                randr = random_int(qh)
                rangap = 1.0 - gap * randr / randmax
                factor = radius * rangap / norm
                for jj in range(Int(gendim)):
                    coord[jj] = factor * coord[jj]
            # ============= dim-1 point of 'Ln s' distribution ===========
            elif islens and issphere:
                if not isgap:
                    isgap = 1
                    gap = 1.0
                randr = random_int(qh)
                rangap = 1.0 - gap * randr / randmax
                factor = rangap / norm
                for jj in range(Int(gendim)):
                    coord[jj] = factor * coord[jj]
            # ============= dim-1 point of 'Ln' distribution ==========
            elif islens and not issphere:
                if not isgap:
                    isgap = 1
                    gap = 1.0
                j = rand(qh) % gendim
                if coord[Int(j)] < 0:
                    coord[Int(j)] = -1.0 - coord[Int(j)] * gap
                else:
                    coord[Int(j)] = 1.0 - coord[Int(j)] * gap
            # ============= point of 'l' distribution ===============
            elif isspiral:
                if dim != 3:
                    fprintf_rbox(qh, 6199, cptr(ferr(qh)), cformat("rbox error: spiral distribution is available only in 3d\n\n"))
                    errexit_rbox(qh, qh_ERRinput)
                coord[0] = libm["cos"](2 * PI * Float64(ii) / Float64(numpoints - 1))
                coord[1] = libm["sin"](2 * PI * Float64(ii) / Float64(numpoints - 1))
                coord[2] = 2.0 * Float64(ii) / Float64(numpoints - 1) - 1.0
            # ============= point of 's' distribution ===============
            elif issphere:
                factor = 1.0 / norm
                if iswidth:
                    randr = random_int(qh)
                    factor *= 1.0 - width * randr / randmax
                for jj in range(Int(dim)):
                    coord[jj] = factor * coord[jj]
            # ============= project 'Zn s' point onto unit sphere ===============
            if isaxis and issphere:
                coord[Int(dim) - 1] = 1.0
                norm = 1.0
                for jj in range(Int(gendim)):
                    norm += coord[jj] * coord[jj]
                norm = sqrt(norm)
                for jj in range(Int(dim)):
                    coord[jj] = coord[jj] / norm
                if iswidth:
                    randr = random_int(qh)
                    coord[Int(dim) - 1] *= 1 - width * randr / randmax
            # ============= project 'Zn' point onto cube ===============
            elif isaxis and not issphere:
                randr = random_int(qh)
                coord[Int(dim) - 1] = 2.0 * randr / randmax - 1.0
            # ============= project 'Ln' point out to sphere ===============
            elif islens:
                coord[Int(dim) - 1] = lensbase
                norm = 0
                for jj in range(Int(dim)):
                    norm += coord[jj] * coord[jj]
                norm = sqrt(norm)
                for jj in range(Int(dim)):
                    coord[jj] = coord[jj] * radius / norm
                coord[Int(dim) - 1] -= lensbase
                if iswidth:
                    randr = random_int(qh)
                    coord[Int(dim) - 1] *= 1 - width * randr / randmax
                if random_int(qh) > randmax / 2:
                    coord[Int(dim) - 1] = -coord[Int(dim) - 1]
            # ============= project 'Wn' point toward boundary ===============
            elif iswidth and not issphere:
                j = rand(qh) % gendim
                if coord[Int(j)] < 0:
                    coord[Int(j)] = -1.0 - coord[Int(j)] * width
                else:
                    coord[Int(j)] = 1.0 - coord[Int(j)] * width
            # ============= scale point to box ===============
            for kk in range(Int(dim)):
                coord[kk] = coord[kk] * box
            # ============= write output ===============
            outcoord(qh, iscdd, out_ptr(coord), dim)
            if coincidentcount < coincidenttotal:
                coincidentcount += 1
                outcoincident(qh, coincidentpoints, coincidentradius, iscdd, out_ptr(coord), dim)
            else:
                coincidentcount += 1

    # ============= write cube vertices ===============
    if addcube:
        for jj in range(Int(cubesize)):
            if iscdd:
                out1(qh, 1.0)
            k = dim - 1
            while k >= 0:
                if jj & (1 << Int(k)):
                    out1(qh, cube)
                else:
                    out1(qh, -cube)
                k -= 1
            fprintf_rbox(qh, 9400, cptr(fout(qh)), cformat("\n"))

    # ============= write diamond vertices ===============
    if adddiamond:
        for jj in range(Int(diamondsize)):
            if iscdd:
                out1(qh, 1.0)
            k = dim - 1
            while k >= 0:
                if jj // 2 != Int(k):
                    out1(qh, 0.0)
                elif jj & 0x1:
                    out1(qh, diamond)
                else:
                    out1(qh, -diamond)
                k -= 1
            fprintf_rbox(qh, 9401, cptr(fout(qh)), cformat("\n"))

    if iscdd:
        fprintf_rbox(qh, 9402, cptr(fout(qh)), cformat("end\nhull\n"))
    _ = commandbuf[0]  # keeps the command buffer alive through the messages
    _ = seedbuf[0]


def roundi(qh: UInt64, a: Float64) raises RboxExit -> Int32:
    """qh_roundi: a rounded to the nearest int, with an rbox error if out of range."""
    if a < 0.0:
        if a - 0.5 < Float64(INT_MIN):
            fprintf_rbox(qh, 6200, cptr(ferr(qh)), cformat("rbox input error: negative coordinate %2.2g is too large.  Reduce 'Bn'\n"), Float64(a))
            errexit_rbox(qh, qh_ERRinput)
        return Int32(a - 0.5)
    else:
        if a + 0.5 > Float64(INT_MAX):
            fprintf_rbox(qh, 6201, cptr(ferr(qh)), cformat("rbox input error: coordinate %2.2g is too large.  Reduce 'Bn'\n"), Float64(a))
            errexit_rbox(qh, qh_ERRinput)
        return Int32(a + 0.5)


def out1(qh: UInt64, a: Float64) raises RboxExit:
    """qh_out1: one coordinate."""
    if isinteger(qh):
        fprintf_rbox(qh, 9403, cptr(fout(qh)), cformat("%d "), Int32(roundi(qh, a + out_offset(qh))))
    else:
        fprintf_rbox(qh, 9404, cptr(fout(qh)), cformat(REAL_1), Float64(a + out_offset(qh)))


def out2n(qh: UInt64, a: Float64, b: Float64) raises RboxExit:
    """qh_out2n: two coordinates and a newline."""
    if isinteger(qh):
        fprintf_rbox(qh, 9405, cptr(fout(qh)), cformat("%d %d\n"), Int32(roundi(qh, a + out_offset(qh))), Int32(roundi(qh, b + out_offset(qh))))
    else:
        fprintf_rbox(qh, 9406, cptr(fout(qh)), cformat(REAL_2n), Float64(a + out_offset(qh)), Float64(b + out_offset(qh)))


def out3n(qh: UInt64, a: Float64, b: Float64, c: Float64) raises RboxExit:
    """qh_out3n: three coordinates and a newline."""
    if isinteger(qh):
        fprintf_rbox(qh, 9407, cptr(fout(qh)), cformat("%d %d %d\n"), Int32(roundi(qh, a + out_offset(qh))), Int32(roundi(qh, b + out_offset(qh))), Int32(roundi(qh, c + out_offset(qh))))
    else:
        fprintf_rbox(qh, 9408, cptr(fout(qh)), cformat(REAL_3n), Float64(a + out_offset(qh)), Float64(b + out_offset(qh)), Float64(c + out_offset(qh)))


def outcoord(qh: UInt64, iscdd: Int, coord: RealOut, dim: Int32) raises RboxExit:
    """qh_outcoord: the dim coordinates at coord and a newline."""
    var p = out_addr(coord)
    if iscdd:
        out1(qh, 1.0)
    for _ in range(Int(dim)):
        out1(qh, load[Float64](p))
        p += 8
    fprintf_rbox(qh, 9396, cptr(fout(qh)), cformat("\n"))


def outcoincident(qh: UInt64, coincidentpoints: Int32, radius: Float64, iscdd: Int, coord: RealOut, dim: Int32) raises RboxExit:
    """qh_outcoincident: coincidentpoints random points within radius of coord."""
    var p: UInt64
    var randr: Float64
    var delta: Float64
    var randmax = RANDOM_MAX
    for _ in range(Int(coincidentpoints)):
        p = out_addr(coord)
        if iscdd:
            out1(qh, 1.0)
        for _ in range(Int(dim)):
            randr = random_int(qh)
            delta = 2.0 * randr / randmax - 1.0
            delta *= radius
            out1(qh, load[Float64](p) + delta)
            p += 8
        fprintf_rbox(qh, 9410, cptr(fout(qh)), cformat("\n"))

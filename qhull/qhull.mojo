# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""C ABI field access and typed out-parameters.
"""
from std.collections import Array
from std.ffi import external_call
from std.memory import Pointer
from raw import load, store
import qhull_layout as layout
from qhull_user import errexit_impl
from qhull_errors import QhullFailure
from cprintf import fprintf, fprintf_stderr
from build_mode import CALLBACKS

# qhT.qhmem (qhmemT), as offsets in qhT
comptime QHMEM = layout.QH_qhmem
comptime QHMEM_BUFSIZE = QHMEM + layout.QHMEM_BUFsize
comptime QHMEM_BUFINIT = QHMEM + layout.QHMEM_BUFinit
comptime QHMEM_TABLESIZE = QHMEM + layout.QHMEM_TABLEsize
comptime QHMEM_NUMSIZES = QHMEM + layout.QHMEM_NUMsizes
comptime QHMEM_LASTSIZE = QHMEM + layout.QHMEM_LASTsize
comptime QHMEM_ALIGNMASK = QHMEM + layout.QHMEM_ALIGNmask
comptime QHMEM_FREELISTS = QHMEM + layout.QHMEM_freelists
comptime QHMEM_SIZETABLE = QHMEM + layout.QHMEM_sizetable
comptime QHMEM_INDEXTABLE = QHMEM + layout.QHMEM_indextable
comptime QHMEM_CURBUFFER = QHMEM + layout.QHMEM_curbuffer
comptime QHMEM_FREEMEM = QHMEM + layout.QHMEM_freemem
comptime QHMEM_FREESIZE = QHMEM + layout.QHMEM_freesize
comptime QHMEM_TEMPSTACK = QHMEM + layout.QHMEM_tempstack
comptime QHMEM_FERR = QHMEM + layout.QHMEM_ferr
comptime QHMEM_ISTRACING = QHMEM + layout.QHMEM_IStracing
comptime QHMEM_CNTQUICK = QHMEM + layout.QHMEM_cntquick
comptime QHMEM_CNTSHORT = QHMEM + layout.QHMEM_cntshort
comptime QHMEM_CNTLONG = QHMEM + layout.QHMEM_cntlong
comptime QHMEM_FREESHORT = QHMEM + layout.QHMEM_freeshort
comptime QHMEM_FREELONG = QHMEM + layout.QHMEM_freelong
comptime QHMEM_TOTBUFFER = QHMEM + layout.QHMEM_totbuffer
comptime QHMEM_TOTDROPPED = QHMEM + layout.QHMEM_totdropped
comptime QHMEM_TOTFREE = QHMEM + layout.QHMEM_totfree
comptime QHMEM_TOTLONG = QHMEM + layout.QHMEM_totlong
comptime QHMEM_MAXLONG = QHMEM + layout.QHMEM_maxlong
comptime QHMEM_TOTSHORT = QHMEM + layout.QHMEM_totshort
comptime QHMEM_TOTUNUSED = QHMEM + layout.QHMEM_totunused
comptime QHMEM_CNTLARGER = QHMEM + layout.QHMEM_cntlarger
comptime QHMEM_TOTLARGER = QHMEM + layout.QHMEM_totlarger

@inline(.always)
def i32(qh: UInt64, offset: Int) -> Int32:
    return load[Int32](qh + UInt64(offset))


@inline(.always)
def set_i32(qh: UInt64, offset: Int, value: Int32):
    store[Int32](qh + UInt64(offset), value)


@inline(.always)
def u32(qh: UInt64, offset: Int) -> UInt32:
    return load[UInt32](qh + UInt64(offset))


@inline(.always)
def set_u32(qh: UInt64, offset: Int, value: UInt32):
    store[UInt32](qh + UInt64(offset), value)


@inline(.always)
def f64(qh: UInt64, offset: Int) -> Float64:
    return load[Float64](qh + UInt64(offset))


@inline(.always)
def set_f64(qh: UInt64, offset: Int, value: Float64):
    store[Float64](qh + UInt64(offset), value)


@inline(.always)
def ptr(qh: UInt64, offset: Int) -> UInt64:
    return load[UInt64](qh + UInt64(offset))


@inline(.always)
def set_ptr(qh: UInt64, offset: Int, value: UInt64):
    store[UInt64](qh + UInt64(offset), value)


@inline(.always)
def flag(obj: UInt64, bit: Int) -> Bool:
    """A one-bit field (qhull_layout <STRUCT>_<field>_BIT) of the struct at obj."""
    return (load[UInt8](obj + UInt64(bit // 8)) >> UInt8(bit % 8)) & 1 != 0


@inline(.always)
def set_flag(obj: UInt64, bit: Int, value: Bool):
    var address = obj + UInt64(bit // 8)
    var mask = UInt8(1) << UInt8(bit % 8)
    var byte = load[UInt8](address)
    store[UInt8](address, (byte | mask) if value else (byte & ~mask))


@inline(.always)
def bits(obj: UInt64, bit: Int, width: Int) -> UInt32:
    """An unsigned bit field of at most 24 bits (qhull_layout _BIT and _WIDTH) of the struct at obj."""
    return (load[UInt32](obj + UInt64(bit // 8)) >> UInt32(bit % 8)) & ((UInt32(1) << UInt32(width)) - 1)


@inline(.always)
def set_bits(obj: UInt64, bit: Int, width: Int, value: UInt32):
    """Stores value into an unsigned bit field of at most 24 bits of the struct at obj (C assignment truncates)."""
    var address = obj + UInt64(bit // 8)
    var shift = UInt32(bit % 8)
    var mask = ((UInt32(1) << UInt32(width)) - 1) << shift
    var word = load[UInt32](address)
    store[UInt32](address, (word & ~mask) | ((value << shift) & mask))


# C out-parameters (T*) that may point to a local of the caller. Mojo marks a call `tail` (the callee
# touches no stack slot of its caller) unless an argument is a pointer of a tracked or any origin, so the
# address of a local passed as a UInt64 is not seen as written by the callee: such parameters are an Out,
# and a function hands the address of its own local only through out_ptr. One that C lets be NULL is a Maybe,
# None for NULL.
comptime Out[T: TrivialRegisterPassable] = Pointer[T, MutAnyOrigin]
comptime Maybe[T: TrivialRegisterPassable] = Optional[Out[T]]
comptime RealOut = Out[Float64]
comptime IntOut = Out[Int32]
comptime BoolOut = Out[UInt32]
comptime SetOut = Out[UInt64]
comptime MaybeReal = Maybe[Float64]
comptime MaybeInt = Maybe[Int32]
comptime MaybeBool = Maybe[UInt32]
comptime MaybeSet = Maybe[UInt64]


@inline(.always)
def out_ptr[T: TrivialRegisterPassable, n: Int](mut cells: Array[T, n]) -> Out[T]:
    """&cells[0] as an out-parameter."""
    return Out[T](unsafe_from_address=Int(cells.unsafe_ptr()))


@inline(.always)
def out_at[T: TrivialRegisterPassable](address: UInt64) -> Out[T]:
    """The out-parameter at address (not a local of the caller), which is not NULL."""
    return Out[T](unsafe_from_address=Int(address))


@inline(.always)
def maybe_at[T: TrivialRegisterPassable](address: UInt64) -> Maybe[T]:
    """The out-parameter at address (not a local of the caller), None for NULL."""
    return Maybe[T](out_at[T](address)) if address else None


@inline(.always)
def out_addr[T: TrivialRegisterPassable](p: Out[T]) -> UInt64:
    """The address of an out-parameter."""
    return UInt64(Int(p))


@inline(.always)
def out_addr[T: TrivialRegisterPassable](p: Maybe[T]) -> UInt64:
    """The address of an out-parameter, NULL for None."""
    return UInt64(Int(p.value())) if p else 0


@inline(.always)
def cstr(text: StaticString) -> UInt64:
    """Address of a nul-terminated string literal."""
    return UInt64(Int(text.unsafe_ptr()))


@inline(.always)
def errexit(qh: UInt64, exitcode: Int32, facet: UInt64 = 0, ridge: UInt64 = 0) raises QhullFailure:
    """Report a fatal Qhull error; C exports translate it at their boundary."""
    errexit_impl(qh, exitcode, facet, ridge)


@inline(.always)
def qh_exit(exitcode: Int32):
    comptime if CALLBACKS:
        external_call["qh_exit", NoneType](exitcode)
    else:
        external_call["exit", NoneType](exitcode)


@inline(.always)
def qh_malloc(size: UInt64) -> UInt64:
    comptime if CALLBACKS:
        return external_call["qh_malloc", UInt64](size)
    else:
        return external_call["malloc", UInt64](size)


@inline(.always)
def qh_free(mem: UInt64):
    comptime if CALLBACKS:
        external_call["qh_free", NoneType](mem)
    else:
        external_call["free", NoneType](mem)

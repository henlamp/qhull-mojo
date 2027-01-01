# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""What all of Qhull uses: C strings, errors, memory and the program's functions."""
from std.ffi import external_call
from std.memory import Pointer
from qhull_user import errexit_impl
from qhull_errors import QhullFailure
from cprintf import fprintf, fprintf_stderr
from build_mode import CALLBACKS
from refs import Ref
from structs import Facet, QhT, Ridge

comptime Maybe[T: AnyType] = Optional[Pointer[T, MutAnyOrigin]]
"""An out-parameter that C lets be NULL. Of any origin, as it may be a local of the caller: Mojo takes a call that gets
no such pointer for one that does not touch the caller's locals."""


@inline(.always)
def maybe[T: AnyType](ref place: T) -> Maybe[T]:
    return Maybe[T](Pointer[T, MutAnyOrigin](unsafe_from_address=Int(Pointer(to=place))))


@inline(.always)
def maybe_at[T: AnyType](place: Ref[T]) -> Maybe[T]:
    """Of the pointer that a C caller gives."""
    return Maybe[T](place.place()) if place else None


@inline(.always)
def value_at[T: ImplicitlyCopyable](place: Ref[T]) -> Optional[T]:
    """What the pointer of a C caller points to, where Qhull only reads it."""
    return Optional[T](place[]) if place else None


@inline(.always)
def cstr(text: StaticString) -> Ref[UInt8]:
    """Address of a nul-terminated string literal."""
    return Ref[UInt8](UInt64(Int(text.unsafe_ptr())))


@inline(.always)
def errexit(qh: Ref[QhT], exitcode: Int32, facet: Ref[Facet] = None, ridge: Ref[Ridge] = None) raises QhullFailure:
    """Report a fatal Qhull error; C exports translate it at their boundary."""
    errexit_impl(qh, exitcode, facet, ridge)


@inline(.always)
def qh_exit(exitcode: Int32):
    comptime if CALLBACKS:
        external_call["qh_exit", NoneType](exitcode)
    else:
        external_call["exit", NoneType](exitcode)


@inline(.always)
def qh_malloc[T: AnyType = NoneType](size: UInt64) -> Ref[T]:
    comptime if CALLBACKS:
        return external_call["qh_malloc", Ref[T]](size)
    else:
        return external_call["malloc", Ref[T]](size)


@inline(.always)
def qh_free[T: AnyType](memory: Ref[T]):
    comptime if CALLBACKS:
        external_call["qh_free", NoneType](memory)
    else:
        external_call["free", NoneType](memory)

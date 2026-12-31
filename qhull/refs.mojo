# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""What Qhull's structs are made of: C pointers that may be NULL, sets of them, and a boolT."""
from std.memory import Pointer


struct Ref[T: AnyType](Boolable, Equatable, TrivialRegisterPassable):
    """A C pointer, which may be NULL, to one T or to several in a row."""
    var address: UInt64

    @inline(.always)
    def __init__(out self):
        """NULL."""
        self.address = 0

    @implicit
    @inline(.always)
    def __init__(out self, none: None):
        self.address = 0

    @inline(.always)
    def __init__(out self, address: UInt64):
        self.address = address

    @inline(.always)
    def __init__(out self, *, ref to: Self.T):
        """Of a field, or another place that stays where it is."""
        self.address = UInt64(Int(Pointer(to=to)))

    @inline(.always)
    def place(self) -> Pointer[Self.T, MutUntrackedOrigin]:
        return Pointer[Self.T, MutUntrackedOrigin](unsafe_from_address=Int(self.address))

    @inline(.always)
    def __getitem__(self) -> ref[MutUntrackedOrigin] Self.T:
        return self.place()[]

    @inline(.always)
    def __bool__(self) -> Bool:
        return self.address != 0

    @inline(.always)
    def __eq__(self, other: Self) -> Bool:
        return self.address == other.address

    @inline(.always)
    def __ne__(self, other: Self) -> Bool:
        return self.address != other.address


__extension Ref:
    @inline(.always)
    def __getitem__[U: TrivialRegisterPassable](self: Ref[U], i: Int) -> ref[MutUntrackedOrigin] U:
        return self.place()[unsafe_offset=i]


struct Set[T: AnyType](Boolable, Equatable, Iterable, TrivialRegisterPassable):
    """A setT of pointers to T, or NULL (qset_r.c): the room, then the elements up to a NULL, and at the end of the room
    the size plus one, or 0 if the set is full."""
    comptime IteratorType[iterable_mut: Bool, //, iterable_origin: Origin[mut=iterable_mut]]: Iterator = Elements[Self.T]

    var address: UInt64

    @inline(.always)
    def __init__(out self):
        """NULL."""
        self.address = 0

    @implicit
    @inline(.always)
    def __init__(out self, none: None):
        self.address = 0

    @inline(.always)
    def __init__(out self, address: UInt64):
        self.address = address

    @inline(.always)
    def __bool__(self) -> Bool:
        return self.address != 0

    @inline(.always)
    def __eq__(self, other: Self) -> Bool:
        return self.address == other.address

    @inline(.always)
    def __ne__(self, other: Self) -> Bool:
        return self.address != other.address

    @inline(.always)
    def maxsize(self) -> Int32:
        return Ref[Int32](self.address)[]

    @inline(.always)
    def slots(self) -> Ref[Ref[Self.T]]:
        """Its elements in a row (SETaddr_)."""
        return Ref[Ref[Self.T]](self.address + 8)

    @inline(.always)
    def __getitem__(self, i: Int) -> ref[MutUntrackedOrigin] Ref[Self.T]:
        return self.slots()[i]

    @inline(.always)
    def __iter__(ref self) -> Self.IteratorType[origin_of(self)]:
        """The elements up to the NULL, none of no set (FOREACHsetelement_). What is written behind the element that the
        loop is at is seen."""
        return Elements[Self.T](self.address + 8 if self else 0)


struct Elements[T: AnyType](Iterator, TrivialRegisterPassable):
    comptime Element = Ref[Self.T]

    var next: UInt64

    @inline(.always)
    def __init__(out self, next: UInt64):
        self.next = next

    @inline(.always)
    def __next__(mut self) raises StopIteration -> Ref[Self.T]:
        if not self.next:
            raise StopIteration()
        var element = Ref[Ref[Self.T]](self.next)[]
        if not element:
            raise StopIteration()
        self.next += 8
        return element


struct CBool(Boolable, TrivialRegisterPassable):
    """A boolT: an unsigned int that is on unless it is 0."""
    var value: UInt32

    @implicit
    @inline(.always)
    def __init__(out self, on: Bool):
        self.value = UInt32(on)

    @inline(.always)
    def __init__(out self, *, value: UInt32):
        self.value = value

    @inline(.always)
    def __bool__(self) -> Bool:
        return self.value != 0

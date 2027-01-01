# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""What Qhull's structs are made of: C pointers that may be NULL, sets of them, and a boolT."""
from std.ffi import external_call
from std.memory import Pointer
from std.sys.info import size_of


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

    @inline(.always)
    def __lt__(self, other: Self) -> Bool:
        return self.address < other.address

    @inline(.always)
    def __gt__(self, other: Self) -> Bool:
        return self.address > other.address

    @inline(.always)
    def __getitem__(self, i: Int) -> ref[MutUntrackedOrigin] Self.T:
        return self.place()[unsafe_offset=i]

    @inline(.always)
    def __add__(self, count: Int) -> Self:
        """Of the element that is count farther on."""
        return Self(self.address + UInt64(count * size_of[Self.T]()))

    @inline(.always)
    def __sub__(self, count: Int) -> Self:
        return self + -count

    @inline(.always)
    def __iadd__(mut self, count: Int):
        self = self + count

    @inline(.always)
    def __isub__(mut self, count: Int):
        self = self + -count

    @inline(.always)
    def of[U: AnyType](self) -> Ref[U]:
        """The same memory as something else."""
        return Ref[U](self.address)


@inline(.always)
def clear[T: AnyType](place: Ref[T]):
    """memset(place, 0, sizeof(T)) for a struct of whole words."""
    comptime assert size_of[T]() % 8 == 0
    var words = place.of[UInt64]()
    for k in range(size_of[T]() // 8):
        words[k] = 0


def copy_elements[T: AnyType](into: Ref[T], source: Ref[T], count: Int):
    _ = external_call["memcpy", UInt64](into, source, UInt64(count * size_of[T]()))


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
    def maxsize(self) -> ref[MutUntrackedOrigin] Int32:
        return Ref[Int32](self.address)[]

    @inline(.always)
    def size_slot(self) -> ref[MutUntrackedOrigin] Int32:
        """The number of its elements plus one, 0 for a full set (SETsizeaddr_)."""
        return Ref[Int32](self.address + 8 + UInt64(Int(self.maxsize()) * 8))[]

    @inline(.always)
    def size(self) -> Int32:
        """The number of its elements (SETreturnsize_); the set is not NULL."""
        var size = self.size_slot()
        return size - 1 if size else self.maxsize()

    @inline(.always)
    def is_empty(self) -> Bool:
        """Without an element, or NULL (SETempty_)."""
        return not self or not self[0]

    @inline(.always)
    def truncate(self, size: Int32):
        """Keeps the first of its elements (SETtruncate_)."""
        self.size_slot() = size + 1
        self[Int(size)] = None

    @inline(.always)
    def place_of(self, element: Ref[Self.T]) -> Int:
        """Where the element is, or the place of the NULL."""
        var i = 0
        while self[i] and self[i] != element:
            i += 1
        return i

    @inline(.always)
    def memory(self) -> Ref[NoneType]:
        return Ref[NoneType](self.address)

    @inline(.always)
    def of[U: AnyType](self) -> Set[U]:
        """The same set, of something else."""
        return Set[U](self.address)

    @inline(.always)
    def slots(self) -> Ref[Ref[Self.T]]:
        """Its elements in a row (SETaddr_)."""
        return Ref[Ref[Self.T]](self.address + 8)

    @inline(.always)
    def first(self) -> Ref[Ref[Self.T]]:
        """Its elements in a row, NULL for no set."""
        return self.slots() if self else None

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


struct CBool(Boolable, Equatable, TrivialRegisterPassable):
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

    @inline(.always)
    def __eq__(self, other: Self) -> Bool:
        return self.value == other.value

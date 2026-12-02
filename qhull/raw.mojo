# Copyright 2026 henlamp.
# SPDX-License-Identifier: Apache-2.0
"""Read and write C ABI object fields in place."""
from std.memory import Pointer


@inline(.always)
def load[T: TrivialRegisterPassable](address: UInt64, index: Int = 0) -> T:
    return Pointer[T, MutUntrackedOrigin](unsafe_from_address=Int(address))[unsafe_offset=index]


@inline(.always)
def store[T: TrivialRegisterPassable](address: UInt64, value: T):
    Pointer[T, MutUntrackedOrigin](unsafe_from_address=Int(address))[unsafe_offset=0] = value

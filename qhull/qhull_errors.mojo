# SPDX-License-Identifier: Apache-2.0
"""Native Qhull failure state; C jumps occur only at exported boundaries."""
from std.ffi import external_call
from std.io import Writer
from qhull_layout import QH_rbox_errexit

# Like NOerrexit=true for cleanup, but native callers retain an error boundary.
comptime NATIVE_CLEANUP_BOUNDARY: UInt32 = 2

@fieldwise_init
struct QhullFailure(ImplicitlyCopyable, Writable):
    var code: Int32
    var restart: Bool
    var jump: UInt64

    def write_to(self, mut writer: Some[Writer]):
        writer.write("Qhull failure ", self.code)

def jump_failure(failure: QhullFailure):
    external_call["longjmp", NoneType](failure.jump, failure.code)
    external_call["abort", NoneType]()

def jump_rbox(qh: UInt64, code: Int32):
    external_call["longjmp", NoneType](qh + UInt64(QH_rbox_errexit), code)
    external_call["abort", NoneType]()

@fieldwise_init
struct RboxExit(ImplicitlyCopyable, Writable):
    var code: Int32

    def write_to(self, mut writer: Some[Writer]):
        writer.write("rbox exit ", self.code)

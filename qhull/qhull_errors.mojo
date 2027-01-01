# SPDX-License-Identifier: Apache-2.0
"""Native Qhull failure state; C jumps occur only at exported boundaries."""
from std.ffi import external_call
from std.io import Writer
from refs import CBool, Ref
from structs import JumpBuffer, QhT

# Like NOerrexit=true for cleanup, but native callers retain an error boundary.
comptime NATIVE_CLEANUP_BOUNDARY = CBool(value=2)

@fieldwise_init
struct QhullFailure(ImplicitlyCopyable, Writable):
    var code: Int32
    var restart: Bool
    var jump: Ref[JumpBuffer]

    def write_to(self, mut writer: Some[Writer]):
        writer.write("Qhull failure ", self.code)

def jump_failure(failure: QhullFailure):
    external_call["longjmp", NoneType](failure.jump, failure.code)
    external_call["abort", NoneType]()

def jump_rbox(qh: Ref[QhT], code: Int32):
    external_call["longjmp", NoneType](Ref(to=qh[].rbox_errexit), code)
    external_call["abort", NoneType]()

@fieldwise_init
struct RboxExit(ImplicitlyCopyable, Writable):
    var code: Int32

    def write_to(self, mut writer: Some[Writer]):
        writer.write("rbox exit ", self.code)

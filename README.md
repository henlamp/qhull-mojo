# qhull-mojo

Reentrant [Qhull](https://www.qhull.org/) in Mojo. Native convex hulls,
with a C ABI for Delaunay triangulation, Voronoi diagrams and halfspace intersection.

Apple Silicon (macOS 15+) · Linux x86-64 (glibc 2.34+, AVX).
This version targets Mojo 1.3.0. Linux AArch64 (ARMv8-A, glibc) is supported
for source builds.

## Install

The [GitHub releases](https://github.com/henlamp/qhull-mojo/releases) provide
Conda packages for macOS ARM64 and Linux x86-64. To use the 0.1.1 build for Mojo 1.2.0 from
[Modular Community](https://prefix.dev/channels/modular-community), create a `pixi.toml`:

```toml
[workspace]
name = "hull-example"
channels = ["https://repo.prefix.dev/modular-community", "https://conda.modular.com/max", "conda-forge"]
platforms = [{ name = "apple-silicon", platform = "osx-arm64", macos = "15.0" }]

[dependencies]
qhull-mojo = "==0.1.1"
```

On Linux, use `platforms = [{ name = "linux-x86", platform = "linux-64", glibc = "2.34" }]`.
Run `pixi install`.

## Example

Save as `hull.mojo`:

```mojo
from qhull_mojo import convex_hull
from std.collections import List

def main() raises:
    var points: List[Float64] = [0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1]
    var hull = convex_hull(points, 3)
    print(len(hull.vertex_indices), hull.volume)
```

```sh
pixi run qhull-mojo-build hull.mojo -o hull
pixi run ./hull
```

`convex_hull` accepts flat Float64 coordinates in 2–32 dimensions and returns
owned vertex/facet indices, area and volume. Invalid hulls raise an error;
facet winding is unspecified.

Use `HullWorkspace` for repeated computations, `convex_hulls(clouds, dimension, workers=4)`
for independent CPU batches in input order, `halfspace_intersection(halfspaces, interior_point, dimension)`
for bounded halfspace intersections, and `hull_inradius(points, dimension)` (or
`HullWorkspace.hull_inradius`) for the largest inscribed ball radius around the origin or a query center.

## C ABI

Link with `pkg-config --cflags --libs qhull-mojo`. For static linking, use
`pkg-config --static --libs qhull-mojo` and replace `-lqhull_mojo_r` with
the installed `lib/qhull-mojo/libqhull_mojo_r.a`.
For upstream `libqhullcpp` and custom C callbacks, use
`pkg-config --cflags --libs qhull-mojo-callbacks` instead. Do not mix the two
archives or another Qhull ABI in the same executable.

## Build and test

```sh
pixi install --locked
pixi run --locked test
pixi run --locked package
pixi run --locked verify-package
```

Tests compare the pinned C reference and upstream C++ wrapper. Package builds
verify the dependency lock and test a fresh installation. On Linux AArch64,
use Mojo 1.3.0, a native C/C++ toolchain, CMake and patchelf and run
`python tools/check.py` from the checkout. Set `MODULAR_LIB` to the Mojo
runtime library directory when the compiler is installed through pip.

## License

Adapted from Qhull 2020.2 at revision
[`d1c2fc0`](https://github.com/qhull/qhull/tree/d1c2fc0caa5f644f3a0f220290d4a868c68ed4f6).
Qhull-derived files follow [COPYING.txt](COPYING.txt); the build tools, tests
and Mojo consumer interface are [Apache-2.0](LICENSE-APACHE).
See [NOTICE](NOTICE) for provenance and modifications.

MAX® and Mojo® are trademarks of Modular, Inc. used under license.

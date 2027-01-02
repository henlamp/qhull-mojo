# Qhull Mojo

Reentrant [Qhull](https://www.qhull.org/) in Mojo for convex hulls, with a C ABI for Delaunay triangulation, Voronoi diagrams and halfspace intersection.

## Install

In a new directory, save this as `pixi.toml`.

```toml
[workspace]
name = "hull-demo"
channels = ["https://repo.prefix.dev/modular-community", "https://conda.modular.com/max", "conda-forge"]
platforms = [
  { name = "apple-silicon", platform = "osx-arm64", macos = "15.0" },
  { name = "linux-x86", platform = "linux-64", glibc = "2.34" },
]

[dependencies]
qhull-mojo = "*"
```

```sh
pixi install
```

The Linux x86-64 package requires AVX. Linux ARM64 support is available from source.

## Use

Save this program as `hull.mojo`.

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

The tetrahedron has four vertices and volume `1/6`. The Mojo API takes flat Float64 coordinates in 2–32 dimensions. Use `HullWorkspace` to reuse allocations and `convex_hulls` for batches. Facet winding is unspecified.

## Build and link

Run `pixi run --locked test` in the checkout to compare against the pinned C reference. Run `pixi run --locked package` and `pixi run --locked verify-package` to test a fresh Conda install.

On Linux ARM64, run `python tools/check.py` with Mojo 1.3.0, a native C/C++ toolchain, CMake and patchelf. Set `MODULAR_LIB` to the Mojo runtime library directory for a pip compiler install.

For C consumers use `pkg-config --cflags --libs qhull-mojo`. For static linking use
`pkg-config --static --libs qhull-mojo` and replace `-lqhull_mojo_r` with the installed
`lib/qhull-mojo/libqhull_mojo_r.a`. Use `qhull-mojo-callbacks` for upstream `libqhullcpp`
or replaceable C callbacks. Use a single Qhull ABI per executable.

## License

[Original Qhull license](COPYING.txt) for the port. [Apache-2.0](LICENSE-APACHE) for the build tools, tests and Mojo consumer interface. [Provenance](NOTICE)

MAX® and Mojo® are trademarks of Modular, Inc. used under license.

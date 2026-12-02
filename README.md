# qhull-mojo

Reentrant [Qhull](https://www.qhull.org/) in Mojo. Convex hulls, Delaunay
triangulation, Voronoi diagrams and halfspace intersection via the C ABI,
with an owning Mojo convex-hull API.

Mojo 1.2.0 · Apple Silicon (macOS 15+) · Linux x86-64 (glibc 2.34+, AVX).

## Build

```sh
pixi install --locked
pixi run --locked package
pixi run --locked verify-package
```

## Install locally

Consumer `pixi.toml` (replace the local channel path):

```toml
[workspace]
name = "hull-example"
channels = ["file:///path/to/qhull-mojo/.build/packages", "https://conda.modular.com/max", "conda-forge"]
platforms = [{ name = "apple-silicon", platform = "osx-arm64", macos = "15.0" }]

[dependencies]
qhull-mojo = "==0.1.0"
```

On Linux, set `platforms = [{ name = "linux-x86", platform = "linux-64", glibc = "2.34" }]`.
Run `pixi install`. Python is used only by the development and test tools.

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

Output: `4 0.16666666666666669`.

`convex_hull` accepts flat Float64 coordinates in 2–32 dimensions and returns
owned vertex/facet indices, area and volume. Facet winding is unspecified;
invalid, degenerate or unrepresentable inputs raise an error.
Create a `HullWorkspace` once for repeated `workspace.convex_hull(points, dimension)` calls.
For independent hulls, use `convex_hulls(clouds, dimension, workers=4)`;
results retain input order. The default is one CPU worker.

## C ABI

Use `pkg-config --cflags --libs qhull-mojo`. For static linking, use
`pkg-config --static --libs qhull-mojo` and replace `-lqhull_mojo_r` with
the installed `lib/qhull-mojo/libqhull_mojo_r.a`.
The default library keeps internal callbacks local and the Mojo API can
coexist with original Qhull.

For applications that replace Qhull's C callbacks (including upstream
`libqhullcpp`), link the separate static archive via
`pkg-config --cflags --libs qhull-mojo-callbacks`. Its weak defaults allow
replacements at link time. Do not mix the two archives or another Qhull ABI
in the same executable.

## Testing

`pixi run --locked test` checks the pinned C reference, C++ wrapper, layouts,
diagnostics, mesh construction and concurrent hulls.
Package builds verify `conda.recipe/build-lock.json` and test a fresh installation.

## License

Adapted from Qhull 2020.2 at revision
[`d1c2fc0`](https://github.com/qhull/qhull/tree/d1c2fc0caa5f644f3a0f220290d4a868c68ed4f6).
Qhull-derived files follow [COPYING.txt](COPYING.txt); the build tools, tests
and Mojo consumer interface are [Apache-2.0](LICENSE-APACHE).
See [NOTICE](NOTICE) for provenance and modifications.

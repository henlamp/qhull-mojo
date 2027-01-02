"""Native C-reference and installed-consumer comparisons for supported native hosts."""
import argparse
import json
import math
import os
import platform
import re
import subprocess
from pathlib import Path

from build import build, upstream
from api_reference import check_reference
from check_cpp import check_cpp
from cases import PROGRAMS, native_cases, case_identity
from project import (ROOT, MOJO_EXPORTS, STATIC_LIBRARY, CALLBACK_LIBRARY,
                     library_names, reference_target_flags, run, runtime_name)
from qhull_layout import check_selected_layout
from check_formats import check_formats


def benchmark(compile_c, work, libraries, runtime_dir):
    results = {}
    for kind, lib in libraries.items():
        executable = work / ("benchmark-" + kind)
        compile_c(ROOT / "tests/benchmark.c", executable, [lib], lib.parent)
        rows = subprocess.check_output([str(executable)], text=True, timeout=120,
                                       env=runtime_environment(runtime_dir)).splitlines()
        results[kind] = [tuple(map(float, row.split())) for row in rows]
    rows = []
    for ref, port in zip(results["reference"], results["mojo"], strict=True):
        if ref[:4] != port[:4] or not math.isclose(ref[4], port[4], rel_tol=1e-12) or not all(0 < t < math.inf for t in (ref[5], port[5])):
            raise ValueError("Benchmark geometry differs from reference")
        rows.append({"dimension": int(ref[0]), "points": int(ref[1]), "vertices": int(ref[2]),
                     "facets": int(ref[3]), "reference_seconds": ref[5], "mojo_seconds": port[5]})
    if len(rows) != 3:
        raise ValueError("Incomplete benchmark")
    for row in rows:
        print(f"{row['dimension']}D {row['points']} points: C {row['reference_seconds']*1e3:.3f} ms; Mojo {row['mojo_seconds']*1e3:.3f} ms")
    return rows


def runtime_environment(runtime_dir, library_dir=None):
    paths = [str(runtime_dir)]
    if library_dir:
        paths.insert(0, str(library_dir))
    return dict(os.environ, **{("DYLD_LIBRARY_PATH" if platform.system() == "Darwin" else "LD_LIBRARY_PATH"): os.pathsep.join(paths)})


def check(lib, source, work):
    check_selected_layout(source / "src/libqhull_r")
    check_formats(source)
    apple = platform.system() == "Darwin"
    cc = os.environ.get("CC", "cc")
    prefix = Path(os.environ.get("CONDA_PREFIX", str(Path(os.environ.get("PIXI_PROJECT_ROOT", ROOT)) / ".pixi/envs/default")))
    runtime_dir = Path(os.environ.get("MODULAR_LIB", str(prefix / "lib")))
    filename = "libqhull_r.8.0.dylib" if apple else "libqhull_r.so.8.0"
    candidate_filename, _ = library_names(apple)
    candidate = lib / candidate_filename
    reference = work / "reference"
    reference.mkdir(parents=True, exist_ok=True)
    sources = sorted((source / "src/libqhull_r").glob("*.c"))
    # Use the same local symbol binding as the packaged library. In particular,
    # testqset_r defines its own qh_fprintf; ELF interposition would otherwise
    # change the reference's diagnostics independently of the Qhull code.
    linker = ["-dynamiclib", "-Wl,-install_name,@rpath/" + filename] if apple else [
        "-shared", "-Wl,-Bsymbolic", "-Wl,-soname," + filename]
    flags = ["-O2", "-ffp-contract=off", *reference_target_flags()]
    run(cc, *flags, "-fPIC", *linker, "-I", source / "src", "-o", reference / filename, *sources, "-lm")

    def compile_c(src, output, linkage, directory, *extra):
        run(cc, *flags, "-I", source / "src", src, *linkage,
            "-Wl,-rpath," + str(directory), "-Wl,-rpath," + str(runtime_dir),
            *extra, "-lm", "-ldl", "-o", output)

    def exports(path):
        args = ["nm", "-gU", str(path)] if apple else ["nm", "-D", "--defined-only", str(path)]
        return {line.split()[-1].removeprefix("_") if apple else line.split()[-1] for line in subprocess.check_output(args, text=True).splitlines() if len(line.split()) >= 3}
    expected, actual = exports(reference / filename), exports(candidate)
    wanted = expected | MOJO_EXPORTS
    if wanted != actual:
        raise RuntimeError(f"C ABI mismatch: missing={sorted(wanted-actual)}, extra={sorted(actual-wanted)}")
    bins = {}
    libraries = {"reference": reference / filename, "mojo": candidate}
    # Make the upstream programs deterministic at their existing seed callsites
    # and at the state testqset_r reads without setting it (ANNOTATEoutput);
    # do not change system clocks, interpose libc, or disable ASLR.
    seeded = {}
    for name, count, text, fixed in (("user_eg", 2, "(int)time(NULL)", "1729"), ("user_eg2", 1, "(int)time(NULL)", "1729"),
                                     ("testqset_r", 1, "qhT qh_qh;", "qhT qh_qh= {0};")):
        original = (source / "src" / PROGRAMS[name]).read_text()
        if original.count(text) != count:
            raise ValueError(f"Pinned upstream program {name} changed")
        seeded[name] = work / f"{name}_seeded.c"
        seeded[name].write_text(original.replace(text, fixed))
    for kind, directory in [("reference", reference), ("mojo", lib)]:
        target = work / kind / "bin"
        target.mkdir(parents=True, exist_ok=True)
        bins[kind] = target
        for name, path in {**PROGRAMS, "consumer": str(ROOT / "tests/consumer.c")}.items():
            src = seeded.get(name, Path(path) if name == "consumer" else source / "src" / path)
            compile_c(src, target / name, [libraries[kind]], directory)
    rows = []
    for program, args, data, code, stderr in native_cases():
        results = [subprocess.run([str(bins[kind] / program), *args], input=data, capture_output=True, timeout=30,
                                  env=dict(runtime_environment(runtime_dir, libraries[kind].parent), QHULL_EXPECT_LIBRARY=str(libraries[kind]))) for kind in ("reference", "mojo")]
        ref, result = results
        # Compare every deterministic diagnostic byte. Only the two explicitly
        # nondeterministic fields are normalized.
        def diagnostic(data):
            data = re.sub(rb"(?m)^(  run-id )\d+", rb"\1<clock>", data)
            return re.sub(rb"(?m)^(  CPU seconds to compute hull \(after input\): )[0-9.eE+\-]+$", rb"\1<timing>", data)
        passed = ref.returncode == result.returncode == code and ref.stdout == result.stdout and (not stderr or diagnostic(ref.stderr) == diagnostic(result.stderr))
        row = dict(case_identity(program, args, data, code, stderr), status="passed" if passed else "failed", reference_exit=ref.returncode, mojo_exit=result.returncode)
        if not passed:
            row.update(reference_stdout=ref.stdout.decode(errors="replace")[:3000], mojo_stdout=result.stdout.decode(errors="replace")[:3000], reference_stderr=ref.stderr.decode(errors="replace")[:3000], mojo_stderr=result.stderr.decode(errors="replace")[:3000])
        rows.append(row)
    report = {"host": [platform.system(), platform.machine()], "exports": len(expected), "cases": rows, "status": "incomplete" if all(row["status"] == "passed" for row in rows) else "failed"}
    (work / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"{sum(row['status']=='passed' for row in rows)}/{len(rows)} native reference cases; {len(expected)} exports")
    if report["status"] == "failed":
        raise RuntimeError(f"Check failures: {work / 'report.json'}")
    # Run the same reentrant-state exercise against the original C library,
    # the Mojo shared library and the Mojo static archive.
    runtime = runtime_dir / runtime_name(apple)
    static_linkage = [lib / STATIC_LIBRARY, runtime]
    for name, linkage in [("reference", [reference / filename]), ("shared", [candidate]),
                           ("static", static_linkage)]:
        program = work / ("reentrant-" + name)
        compile_c(ROOT / "tests/reentrant.c", program, linkage, lib if name != "reference" else reference, "-pthread")
        if name == "static":
            symbols = subprocess.check_output(["nm", "-g", str(program)], text=True)
            if not re.search(r"(?m)^\s*[0-9a-fA-F]+\s+T\s+_?qh_new_qhull$", symbols):
                raise ValueError("Static consumer does not define qh_new_qhull")
        run(program, timeout=60, env=runtime_environment(runtime_dir))
    adapter = work / "abi-adapter"
    compile_c(ROOT / "tests/abi_adapter.c", adapter, static_linkage, lib)
    run(adapter, timeout=30, env=runtime_environment(runtime_dir))
    invalid_diagnostic = subprocess.run([str(adapter), "--null-diagnostic"], capture_output=True,
                                        timeout=30, env=runtime_environment(runtime_dir))
    if invalid_diagnostic.returncode != 5 or b"QH6241" not in invalid_diagnostic.stderr:
        raise ValueError("Null diagnostic did not terminate with qh_ERRqhull")
    compatibility = work / "callback-consumer"
    compile_c(ROOT / "tests/compat_callbacks.c", compatibility,
              [lib / CALLBACK_LIBRARY, runtime], lib)
    run(compatibility, timeout=30, env=runtime_environment(runtime_dir))
    coexist = work / "coexist"
    run(cc, *flags, ROOT / "tests/coexist.c", "-Wl,-rpath," + str(runtime_dir), "-ldl", "-o", coexist)
    run(coexist, reference / filename, candidate, timeout=30,
        env=runtime_environment(runtime_dir))
    # Link only Mojo translation units. The standalone C variadic/data shim is
    # intentionally absent, as it will be in a native Mojo consumer.
    core = work / ("native-core.dylib" if apple else "native-core.so")
    core_objects = [lib / "objects" / (path.stem + ".o") for path in sorted((ROOT / "abi").glob("*.mojo"))]
    core_flags = (["-dynamiclib", "-Wl,-install_name,@rpath/" + core.name] if apple else
                  ["-shared", "-Wl,-z,defs", "-Wl,-Bsymbolic"])
    run(cc, *flags, *core_flags, "-Wl,-rpath," + str(runtime_dir),
        "-o", core, *core_objects, runtime, "-lm", "-ldl")
    run(coexist, reference / filename, core, timeout=30, env=runtime_environment(runtime_dir))
    mesh_outputs = []
    for name, linkage, path in (("reference", reference / filename, reference),
                                ("native", core, work)):
        mesh = work / ("mesh-" + name)
        compile_c(ROOT / "tests/mesh_sequence.c", mesh, [linkage], path)
        mesh_outputs.append(subprocess.check_output([str(mesh)], timeout=30,
                                                     env=runtime_environment(runtime_dir)))
    if mesh_outputs[0] != mesh_outputs[1]:
        raise ValueError("MuJoCo-style mesh construction differs from C")
    print("PASS: native mesh construction and error boundary")
    def compile_consumer(source, program):
        run(lib / "qhull-mojo-build", source, "-o", program, "--prefix", runtime_dir.parent,
            "--modules", ROOT / "src", "--library", lib,
            "--compiler", os.environ.get("MOJO", "mojo"), timeout=120)
    program = work / "mojo-consumer"
    compile_consumer(ROOT / "examples/hull.mojo", program)
    run(program, timeout=30)
    compile_consumer(ROOT / "tests/mojo_api.mojo", program)
    run(program, timeout=30)
    api = work / "api-consumer"
    compile_consumer(ROOT / "tests/api_reference.mojo", api)
    bits = work / "api-bits-reference"
    compile_c(ROOT / "tests/api_bits_reference.c", bits, [libraries["reference"]], reference)
    report["api_cases"] = check_reference(bins["reference"] / "qhull", bits, api,
                                          runtime_environment(runtime_dir, reference), runtime_environment(runtime_dir, lib))
    run("mojo", "run", "--Werror", "-I", ROOT / "qhull", ROOT / "tests/sort.mojo", timeout=60)
    run("mojo", "run", "--Werror", "--optimization-level", "3", "-I", ROOT / "qhull",
        ROOT / "tests/memory.mojo", timeout=60)
    run("mojo", "run", "--Werror", "-I", ROOT / "qhull", ROOT / "tests/struct_layout.mojo", timeout=60)
    check_cpp(lib, source, work / "cpp-consumer")
    report["reentrant_and_static"] = "passed"
    report["abi_adapter"] = "passed"
    report["mojo_consumer"] = "passed"
    report["coexistence"] = "passed"
    report["native_core"] = "passed"
    report["format_types"] = "passed"
    report["native_layout"] = "passed"
    report["cleanup_out_pointers"] = "passed"
    report["mesh_sequence"] = "passed"
    report["replaceable_callbacks"] = "passed"
    report["cpp_compatibility"] = "passed"
    report["sort_order"] = "passed"
    report["benchmark"] = benchmark(compile_c, work, libraries, runtime_dir)
    report["status"] = "passed"
    (work / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path, default=ROOT / "build")
    parser.add_argument("--upstream", type=Path, default=ROOT / ".build/upstream")
    parser.add_argument("--work", type=Path, default=ROOT / ".build/native-test")
    parser.add_argument("--no-build", action="store_true")
    args = parser.parse_args()
    source = upstream(args.upstream.resolve())
    if not args.no_build:
        build(args.library.resolve(), source)
    check(args.library.resolve(), source, args.work.resolve())

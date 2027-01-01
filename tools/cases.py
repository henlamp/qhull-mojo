"""Deterministic reference cases and their acceptance identities."""
import hashlib
import itertools
import random

PROGRAMS = {
    "qhull": "qhull/unix_r.c", "qconvex": "qconvex/qconvex_r.c",
    "qdelaunay": "qdelaunay/qdelaun_r.c", "qhalf": "qhalf/qhalf_r.c",
    "qvoronoi": "qvoronoi/qvoronoi_r.c", "rbox": "rbox/rbox_r.c",
    "user_eg": "user_eg/user_eg_r.c", "user_eg2": "user_eg2/user_eg2_r.c",
    "testqset_r": "testqset_r/testqset_r.c",
}


def cloud_data(dim, cloud):
    return (f"{dim}\n{len(cloud)}\n" + "\n".join(" ".join(map(str, p)) for p in cloud) + "\n").encode()


def points(dim, n, seed):
    rng = random.Random(seed)
    return cloud_data(dim, [[rng.randrange(-1000, 1000) for _ in range(dim)] for _ in range(n)])


def native_cases():
    cases = [("consumer", [], b"", 0)]
    for dim in (2, 3, 4, 5):
        for seed in (1, 17, 97):
            data = points(dim, 25, seed)
            cases += [("qconvex", ["Qt", "i"], data, 0), ("qhull", ["Qt", "n"], data, 0)]
    for dim in (2, 3):
        data = points(dim, 20, 5)
        cases += [("qdelaunay", ["Qt", "i"], data, 0), ("qvoronoi", ["p"], data, 0)]
    cases += [("rbox", ["20", "D3", "t123"], b"", 0), ("qhalf", ["H0,0", "Fp"], b"3\n4\n1 0 -1\n-1 0 -1\n0 1 -1\n0 -1 -1\n", 0), ("qconvex", ["Qt", "i"], b"3\n3\n0 0 0\n1 0 0\n0 1 0\n", 1)]
    strict = [(program, args, data, code, True) for program, args, data, code in cases]
    strict.extend([
        ("rbox", ["20", "D0"], b"", 1, True),
        ("rbox", ["10", "D201"], b"", 1, True),
        ("rbox", ["20", "D3", "invalid"], b"", 1, True),
        ("qhull", ["QInvalid"], b"3\n5\n0 0 0\n1 0 0\n0 1 0\n0 0 1\n1 1 1\n", 1, True),
        ("qconvex", ["Qt", "QJ", "QR123", "i"], b"3\n5\n0 0 0\n1 0 0\n0 1 0\n1 1 0\n.5 .5 0\n", 0, True),
    ])
    # Compare diagnostics too; the runner removes only recorded clock/timing fields.
    strict.extend((name, args, b"", 0, True) for name, args in
                  (("user_eg", []), ("user_eg2", []), ("testqset_r", ["10000"])))
    clouds = []
    rng = random.Random(74)
    for dim in (2, 3, 4, 5, 6):
        for count in (dim + 1, 20, 60):
            for scale in (1e-8, 1., 1e8):
                clouds.append((dim, [[rng.uniform(-1, 1) * scale for _ in range(dim)] for _ in range(count)]))
    for dim in (2, 3, 4, 5):
        cloud = [[(-1)**((i >> j) & 1) for j in range(dim)] for i in range(2**dim)]
        clouds.append((dim, list(cloud)))
        for i in range(3):
            cloud.append(cloud[i])
            clouds.append((dim, list(cloud)))
    for dim, cloud in clouds:
        data = cloud_data(dim, cloud)
        for program, args in [("qconvex", ["Qt", "i"]), ("qhull", ["Qt", "n"]),
                              ("qconvex", ["Qt", "FA", "FS"]), ("qconvex", ["Qt", "Tv", "i"])]:
            strict.append((program, args, data, 0, True))
    rng = random.Random(123)
    for dim in (2, 3, 4):
        for cloud in (list(itertools.product((-1.0, 1.0), repeat=dim)),
                      [[rng.uniform(-1, 1) for _ in range(dim)] for _ in range(30)]):
            data = cloud_data(dim, cloud)
            for arg in ("G", "Gv", "Ga", "Gc", "Gp", "Gah", "Gicvprh", "GD0v"):
                if arg == "GD0v" and dim != 4:
                    continue
                strict.append(("qhull", [arg], data, 0, True))
    # Native generators and higher-dimensional hull construction.
    for dim in (2, 3, 4, 7):
        for option in ("s", "c", "d", "x", "y", "W0.1", "B2", "O0.1", "n", "z", "M1,2,3"):
            strict.append(("rbox", ["13", f"D{dim}", "t123", option], b"", 0, True))
    for dim in (7, 9):
        data = points(dim, dim + 12, 277)
        for args in (["Qt", "i"], ["Qt", "Fv"], ["Qt", "FN"], ["Qt", "FA", "FS"],
                     ["Q9", "TA4", "i"], ["Qx", "Qt", "i"]):
            strict.append(("qhull", args, data, 0, True))
    # Qhull's own checks after every point (Tc): a visible facet keeps the size of its emptied sets.
    for dim in (2, 3, 4, 5):
        strict.append(("qconvex", ["Qt", "Tc", "i"], points(dim, 25, 1), 0, True))
    return strict


def case_identity(program, args, data, code, stderr):
    return {"program": program, "args": args, "input_sha256": hashlib.sha256(data).hexdigest(),
            "expected_exit": code, "compare_stderr": stderr}


def api_cases():
    for dim in range(2, 33):
        yield dim, [[0.0] * dim] + [[float(i == j) for j in range(dim)] for i in range(dim)], True
    rng = random.Random(981)
    for dim in range(2, 9):
        for seed in range(6):
            cloud = [[rng.uniform(-1, 1) for _ in range(dim)] for _ in range(20 if dim < 6 else dim + 4)]
            if seed % 2 == 0:
                cloud += [cloud[0], cloud[1]]
            yield dim, cloud, False


def api_identity(dim, cloud):
    return {"dimension": dim, "point_count": len(cloud),
            "input_sha256": hashlib.sha256(cloud_data(dim, cloud)).hexdigest()}

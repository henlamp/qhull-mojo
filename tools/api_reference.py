"""Compare the public Mojo API to Qhull topology and measurements."""
import hashlib
import json
import math
import struct
import subprocess
import sys
from pathlib import Path

from cases import api_cases, api_identity, cloud_data


def result(dim, point_count, vertices, facets, area, volume):
    vertex_set = set(vertices)
    facets = [tuple(sorted(facet)) for facet in facets]
    if (len(vertex_set) != len(vertices) or len(set(facets)) != len(facets)
            or any(not 0 <= v < point_count for v in vertices)
            or any(len(f) != dim or len(set(f)) != dim or not set(f) <= vertex_set for f in facets)
            or not all(math.isfinite(v) and v > 0 for v in (area, volume))):
        raise ValueError("Invalid hull topology or measurements")
    topology = json.dumps([sorted(vertices), sorted(facets)], separators=(",", ":"))
    return {"vertices": len(vertices), "facets": len(facets), "topology_sha256": hashlib.sha256(topology.encode()).hexdigest(),
            "area": area, "volume": volume}


def reference(executable, dim, cloud, env):
    lines = subprocess.check_output([str(executable), "Qt", "i", "Fx", "FS"],
                                    input=cloud_data(dim, cloud), env=env, timeout=30).decode().splitlines()
    count = int(lines[0])
    facets = [list(map(int, line.split())) for line in lines[1:count + 1]]
    vertex_count = int(lines[count + 1])
    vertices = list(map(int, lines[count + 2:count + 2 + vertex_count]))
    _, area, volume = map(float, lines[count + 3 + vertex_count].split())
    return result(dim, len(cloud), vertices, facets, area, volume)


def consumer(executable, dim, cloud, env=None):
    command = [str(executable), str(dim), "--bits", *bit_arguments(cloud)]
    lines = subprocess.check_output(command, env=env, text=True, timeout=30).splitlines()
    dimension, vertices, facets, area, volume, area_bits, volume_bits = lines[0].split()
    nv, nf = int(vertices), int(facets)
    indices = list(map(int, lines[1:]))
    if int(dimension) != dim or len(indices) != nv + nf * dim:
        raise ValueError("Wrong public API result shape")
    return dict(result(dim, len(cloud), indices[:nv], [indices[i:i + dim] for i in range(nv, len(indices), dim)], float(area), float(volume)),
                area_bits=int(area_bits), volume_bits=int(volume_bits))


def bit_arguments(cloud):
    return [str(struct.unpack("=Q", struct.pack("=d", v))[0]) for point in cloud for v in point]


def reference_bits(executable, dim, cloud, env):
    raw = subprocess.check_output([str(executable), str(dim), *bit_arguments(cloud)], env=env, text=True, timeout=30)
    area, volume = map(int, raw.split())
    return {"area_bits": area, "volume_bits": volume}


def compare(actual, expected, identity, simplex):
    fields = ("vertices", "facets", "topology_sha256", "area_bits", "volume_bits")
    if any(actual[k] != expected[k] for k in fields) or any(not math.isclose(actual[k], expected[k], rel_tol=2e-12) for k in ("area", "volume")):
        raise ValueError(f"API differs from Qhull: {identity}")
    if simplex and not math.isclose(actual["volume"], 1 / math.factorial(identity["dimension"]), rel_tol=2e-12):
        raise ValueError(f"Wrong simplex volume: {identity}")


def check_reference(reference_exe, bits_exe, consumer_exe, reference_env, consumer_env):
    rows = []
    for dim, cloud, simplex in api_cases():
        identity = api_identity(dim, cloud)
        expected = dict(reference(reference_exe, dim, cloud, reference_env), **reference_bits(bits_exe, dim, cloud, reference_env))
        compare(consumer(consumer_exe, dim, cloud, consumer_env), expected, identity, simplex)
        rows.append(dict(identity, **expected, status="passed"))
    print(f"{len(rows)}/{len(rows)} public Mojo API/reference cases")
    return rows


def validated_cases(report):
    for (dim, cloud, simplex), expected in zip(api_cases(), report["api_cases"], strict=True):
        identity = api_identity(dim, cloud)
        if expected["status"] != "passed" or any(expected[k] != v for k, v in identity.items()):
            raise ValueError("Missing API reference evidence")
        yield dim, cloud, simplex, identity, expected


def check_installed(executable, report):
    for dim, cloud, simplex, identity, expected in validated_cases(report):
        compare(consumer(executable, dim, cloud), expected, identity, simplex)
    print(f"PASS: {len(report['api_cases'])} installed Mojo API cases")


if __name__ == "__main__":
    check_installed(Path(sys.argv[1]).resolve(), json.loads(Path(sys.argv[2]).read_text()))

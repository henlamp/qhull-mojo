"""Verify Qhull diagnostic format strings and native variadic argument types."""
import ast
import collections
import io
import os
import re
import subprocess
import tokenize

from project import ROOT


NATIVE = {"fprintf", "fprintf_stderr", "fprintf_rbox"}
HELPERS = {"real_1", "fprintf_buffer", "delete_interior_vertices"}
C_NAMES = {"qh_" + name for name in NATIVE}
LEX_C = re.compile(r'"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])*\'|[A-Za-z_]\w*|\d+|[^\s]', re.S)
# Fixed 64-bit, Float64 configuration; the reference disables short-memory tracing.
DISABLED = {6011, 6083, 6084, 8140, 8141, 8142}


def calls(tokens, names):
    """Split balanced argument lists into token index ranges."""
    for i, token in enumerate(tokens[:-1]):
        if token not in names or tokens[i+1] != "(" or (i and tokens[i-1] == "def"):
            continue
        depth, start, args = 1, i+2, []
        for j in range(start, len(tokens)):
            part = tokens[j]
            if part in ("(", "[", "{"):
                depth += 1
            elif part in (")", "]", "}"):
                depth -= 1
            elif part == "," and depth == 1:
                args.append((start, j))
                start = j+1
            if depth == 0:
                if start < j:
                    args.append((start, j))
                yield token, args
                break


def literal(expr, constants):
    if expr in constants:
        return constants[expr]
    for candidate in (expr, "(" + expr + ")"):
        try:
            value = ast.literal_eval(candidate)
            return value if isinstance(value, str) else None
        except (ValueError, SyntaxError):
            continue
    return None


def reference_formats(source):
    found = collections.defaultdict(set)
    for path in sorted((source / "src/libqhull_r").glob("*.c")):
        text = subprocess.check_output([os.environ.get("CC", "cc"), "-E", "-P", str(path)], text=True)
        tokens = LEX_C.findall(text)
        for name, ranges in calls(tokens, C_NAMES):
            pos = 0 if name.endswith("_stderr") else 2
            if len(ranges) <= pos+1:
                continue
            code, fmt = (tokens[a:b] for a, b in ranges[pos:pos+2])
            if len(code) == 1 and code[0].isdigit() and all(t.startswith('"') for t in fmt):
                value = literal(" ".join(fmt), {})
                if value is not None:
                    found[(name.removeprefix("qh_"), int(code[0]))].add(value)
    # These three sites use local format/end-string variables in the C source.
    # The Mojo port selects the same literals in separate branches.
    text = (source / "src/libqhull_r/io_r.c").read_text()
    for code, function, var in (
        (9097, "qh_printfacet2math", "pointfmt"),
        (9109, "qh_printfacet3math", "pointfmt"),
        (9110, "qh_printfacet3math", "endfmt"),
    ):
        start = text.index("void " + function + "(")
        end = text.index("\n}", start)
        strings = re.findall(r'\b' + var + r'\s*=\s*("(?:\\.|[^"\\])*")\s*;', text[start:end])
        if not strings:
            raise ValueError(f"Missing upstream {function} {var} declarations")
        found[("fprintf", code)] = {ast.literal_eval(s) for s in strings}
    return found


def argument_types(fmt):
    types = []
    while (i := fmt.find("%")) >= 0:
        fmt = fmt[i:]
        if fmt.startswith("%%"):
            fmt = fmt[2:]
            continue
        match = re.match(r"%[-+ #0.123456789]*(l)?([aAeEfFgGspdicuxXo])", fmt)
        if not match:
            raise ValueError(f"Unsupported diagnostic format: {fmt!r}")
        wide, spec = match.groups()
        types.append("Float64" if spec in "aAeEfFgG" else
                     "cptr" if spec in "sp" else
                     ("Int64" if wide else "Int32") if spec in "dic" else
                     ("UInt64" if wide else "UInt32"))
        fmt = fmt[len(match[0]):]
    return types


def native_formats():
    paths = sorted((ROOT / "qhull").glob("*.mojo"))
    constants = {}
    for path in paths:
        for name, expr in re.findall(r"^comptime[ \t]+(\w+)(?::[^=\n]+)?[ \t]*=[ \t]*(.+)$", path.read_text(), re.M):
            value = literal(expr, {})
            if value is not None:
                constants[name] = value
    found = collections.defaultdict(set)
    count = 0
    for path in paths:
        text = path.read_text()
        starts = [0]
        for line in text.splitlines(keepends=True):
            starts.append(starts[-1] + len(line))
        def offset(pos):
            return starts[pos[0]-1] + pos[1]
        tokens = [t for t in tokenize.generate_tokens(io.StringIO(text).readline)
                  if t.type not in {tokenize.COMMENT, tokenize.NL, tokenize.NEWLINE,
                                    tokenize.INDENT, tokenize.DEDENT, tokenize.ENDMARKER}]
        for name, ranges in calls([t.string for t in tokens], NATIVE | HELPERS):
            args = [text[offset(tokens[a].start):offset(tokens[b-1].end)] for a, b in ranges]
            if name in HELPERS:
                pos = 1 if name == "delete_interior_vertices" else 2
                if args[pos].isdigit():
                    fmt = constants["REAL_1"] if name == "real_1" else literal(args[pos+1], constants)
                    if fmt is None:
                        raise ValueError(f"Unresolved helper format in {path.name}: {args}")
                    found[("fprintf", int(args[pos]))].add(fmt)
                continue
            pos = 0 if name == "fprintf_stderr" else 1
            code = args[pos]
            match = re.fullmatch(r"cformat\((.*)\)", args[pos+2], re.S)
            if not match:
                raise ValueError(f"Unresolved format in {path.name}: {args}")
            expr = match[1]
            fmt = literal(expr, constants)
            if fmt is None and expr == "fmt":
                fmt = {"qhull_global.mojo": "%s", "qhull_poly.mojo": "%d%d%d"}.get(path.name)
            if fmt is None:
                raise ValueError(f"Unresolved format in {path.name}: {expr}")
            expected = argument_types(fmt)
            actual = [arg.split("(", 1)[0].strip() for arg in args[pos+3:]]
            # a pointer is given by its address
            actual = ["cptr" if kind == "cformat" or arg.rstrip().endswith(".address") else kind
                      for kind, arg in zip(actual, args[pos+3:], strict=True)]
            if path.name == "cprintf.mojo" and code == "6241" and actual == ["fmt"]:
                actual = ["cptr"]  # CPtr parameter of print_before.
            if expected != actual:
                raise ValueError(f"{path.name} QH{code}: {expected} != {actual}")
            count += 1
            if code.isdigit() and expr != "fmt":
                found[(name, int(code))].add(fmt)
    return found, count


def check_formats(source):
    reference = reference_formats(source)
    native, count = native_formats()
    for code in DISABLED:
        del reference[("fprintf", code)]
    if reference != native:
        differences = [(k, reference.get(k), native.get(k))
                       for k in sorted(reference.keys() | native.keys())
                       if reference.get(k) != native.get(k)]
        raise ValueError(f"Qhull diagnostic format drift: {differences}")
    print(f"PASS: {len(native)} upstream diagnostic codes, {count} typed variadic call sites")

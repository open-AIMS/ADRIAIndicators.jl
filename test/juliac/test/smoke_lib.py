"""Call every exported wrapper through ctypes and compare with pure-Python references.

    cd test/juliac && python3 -I test/smoke_lib.py build/lib/libadriaindicators.so

Standard library only. The inputs mirror test/juliac/src/synthetic.jl.
"""

import ctypes
import itertools
import math
import sys

# Loading the library initialises the Julia runtime; no jl_init call is needed.
lib = ctypes.CDLL(sys.argv[1], mode=ctypes.RTLD_GLOBAL)

F64, F32, I64, U8 = ctypes.c_double, ctypes.c_float, ctypes.c_int64, ctypes.c_uint8
P = ctypes.POINTER


def bind(name, *argtypes):
    # argtypes are required: without them ctypes passes Python ints as 32-bit C ints.
    f = getattr(lib, name)
    f.restype = ctypes.c_int
    f.argtypes = list(argtypes)
    return f


DIMS4 = (I64, I64, I64, I64)
rtc_f64 = bind("adria_relative_taxa_cover_f64", P(F64), *DIMS4, P(F64), P(F64))
rtc_f32_f64 = bind("adria_relative_taxa_cover_f32_f64", P(F32), *DIMS4, P(F64), P(F32))
ltmp_f64 = bind(
    "adria_relative_cover_to_ltmp_cover_f64", P(F64), *DIMS4, P(F64), P(F64), I64, P(F64)
)
juv_f32_f64 = bind(
    "adria_juvenile_indicator_f32_f64",
    P(F32), *DIMS4, P(U8), P(F64), P(F64), F64, P(F32),
)
rci_f64 = bind("adria_reef_condition_index_f64", P(F64), P(F64), P(F64), I64, I64, P(F64))
scen_f64 = bind("adria_scenario_metric_f64", P(F64), *DIMS4, P(F64), U8, U8, P(F64))

NT, NG, NS, NL = 3, 2, 4, 5
MAX_JUV_DENSITY = 51.8


def indices(*dims):
    """1-based index tuples in column-major (Fortran) order."""
    for rev in itertools.product(*(range(1, d + 1) for d in reversed(dims))):
        yield rev[::-1]


def fortran(ctype, f, *dims):
    """Column-major buffer of `ctype` filled with f(*index)."""
    values = [f(*i) for i in indices(*dims)]
    return (ctype * len(values))(*values)


def cover(t, g, s, l):
    return 0.01 * (1 + (t + 2 * g + 3 * s + 5 * l) % 7)


def area(l):
    return 1.0e5 * l


def reef(l):
    return 1.5e5 * l


def is_juvenile(g, s):
    return s <= 2


def diameter(g, s):
    return 0.025 * s


# Thresholds probed by the RCI inputs, as in synth_rci: column 4c + i + 1 (c, i 0-based)
# puts criterion c at (row 1) and just below (row 2) its threshold for level i + 2. The next
# criterion meets every level and the third none.
RCI_PROBES = (
    (0.15, 0.25, 0.35, 0.45),
    (0.25, 0.30, 0.35, 0.45),
    (0.20, 0.25, 0.30, 0.35),
)
RCI_NT, RCI_NL = 2, 12


def rci_input(k):
    def value(row, col):
        c, i = divmod(col - 1, 4)
        if k == c:
            return RCI_PROBES[c][i] - 0.001 * (row - 1)
        return 1.0 if k == (c + 1) % 3 else 0.0

    return value


RCI_CRIT = (
    (0.05, 0.15, 0.25, 0.35, 0.45),  # LTMP cover
    (0.15, 0.25, 0.30, 0.35, 0.45),  # relative shelter volume
    (0.15, 0.20, 0.25, 0.30, 0.35),  # juvenile indicator
)
RCI_VALUES = (0.1, 0.3, 0.5, 0.7, 0.9)


def rci(*inputs):
    value = 0.1
    for i, level in enumerate(RCI_VALUES):
        if sum(x >= crit[i] for x, crit in zip(inputs, RCI_CRIT)) >= 2:
            value = level
    return value


failures = []


def check(name, got, ref, rtol):
    ref = list(ref)
    bad = [
        (i, g, r) for i, (g, r) in enumerate(zip(got, ref))
        if not math.isclose(g, r, rel_tol=rtol, abs_tol=0.0)
    ]
    if len(got) != len(ref) or bad:
        failures.append(name)
        print(f"MISMATCH {name}: {bad[:3]}")


def check_status(name, status, expected):
    if status != expected:
        failures.append(name)
        print(f"MISMATCH {name}: returned {status}, expected {expected}")


rc64 = fortran(F64, cover, NT, NG, NS, NL)
rc32 = fortran(F32, cover, NT, NG, NS, NL)
area64 = fortran(F64, area, NL)
reef64 = fortran(F64, reef, NL)
total_area = sum(area(l) for l in range(1, NL + 1))

out = (F64 * (NT * NG))()
check_status("rtc_f64", rtc_f64(rc64, NT, NG, NS, NL, area64, out), 0)
rtc_ref = [
    sum(cover(t, g, s, l) * area(l) for s in range(1, NS + 1) for l in range(1, NL + 1))
    / total_area
    for t, g in indices(NT, NG)
]
check("rtc_f64", out, rtc_ref, 1e-12)

out32 = (F32 * (NT * NG))()
check_status("rtc_f32_f64", rtc_f32_f64(rc32, NT, NG, NS, NL, area64, out32), 0)
check("rtc_f32_f64", out32, rtc_ref, 1e-5)

out = (F64 * (NT * NG * NS * NL))()
check_status("ltmp_f64", ltmp_f64(rc64, NT, NG, NS, NL, area64, reef64, 4, out), 0)
ltmp_ref = (cover(*i) * area(i[3]) / reef(i[3]) for i in indices(NT, NG, NS, NL))
check("ltmp_f64", out, ltmp_ref, 1e-12)

mask = fortran(U8, is_juvenile, NG, NS)
diameters = fortran(F64, diameter, NG, NS)
max_juv_area = MAX_JUV_DENSITY * math.pi / 4 * max(
    diameter(g, s) for g, s in indices(NG, NS) if is_juvenile(g, s)
) ** 2
out32 = (F32 * (NT * NL))()
status = juv_f32_f64(
    rc32, NT, NG, NS, NL, mask, area64, diameters, MAX_JUV_DENSITY, out32
)
check_status("juv_f32_f64", status, 0)
juv_ref = (
    sum(cover(t, g, s, l) for g, s in indices(NG, NS) if is_juvenile(g, s)) / max_juv_area
    for t, l in indices(NT, NL)
)
check("juv_f32_f64", out32, juv_ref, 1e-5)

lc, sv, ji = (fortran(F64, rci_input(k), RCI_NT, RCI_NL) for k in range(3))
out = (F64 * (RCI_NT * RCI_NL))()
check_status("rci_f64", rci_f64(lc, sv, ji, RCI_NT, RCI_NL, out), 0)
rci_ref = (
    rci(*(rci_input(k)(*i) for k in range(3))) for i in indices(RCI_NT, RCI_NL)
)
check("rci_f64", out, rci_ref, 1e-12)

# Asymmetric flags catch is_relative and return_relative being swapped.
for is_relative, return_relative in ((1, 1), (0, 0), (1, 0), (0, 1)):
    name = f"scen_f64(is_relative={is_relative}, return_relative={return_relative})"
    out = (F64 * (NT * NG * NS))()
    status = scen_f64(rc64, NT, NG, NS, NL, area64, is_relative, return_relative, out)
    check_status(name, status, 0)
    weight = area if is_relative else (lambda l: 1.0)
    scale = total_area if return_relative else 1.0
    scen_ref = (
        sum(cover(t, g, s, l) * weight(l) for l in range(1, NL + 1)) / scale
        for t, g, s in indices(NT, NG, NS)
    )
    check(name, out, scen_ref, 1e-12)

# Error paths: a non-positive size is rejected before wrapping; an invalid location_dim
# makes the package throw, which the wrapper catches.
out = (F64 * (NT * NG * NS * NL))()
check_status("rtc_zero_dim", rtc_f64(rc64, 0, NG, NS, NL, area64, out), 1)
check_status(
    "ltmp_bad_location_dim", ltmp_f64(rc64, NT, NG, NS, NL, area64, reef64, 7, out), 2
)

if failures:
    print(f"smoke_lib FAILED: {', '.join(failures)}")
    sys.exit(1)
print("smoke_lib ok")

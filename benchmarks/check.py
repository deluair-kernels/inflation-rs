"""Independent calendar, direct integer division and continuous-time quadrature."""

import calendar
import datetime
import itertools
import json
import math
import platform
import statistics
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.special import ndtr


def output(*args, **kw):
    return subprocess.check_output(args, text=True, **kw).strip()


def measure(lines, checksum):
    runs = [tuple(map(int, row.split())) for row in lines]
    assert len(runs) == 11 and all(c == checksum for _, c in runs)
    times = [n for n, _ in runs[2:]]
    return {
        "samples_ns": times,
        "median_ns": statistics.median(times),
        "checksum": runs[-1][1],
    }


source = Path("benchmarks/cpi.txt")
cpi = np.loadtxt(source, dtype=np.int64).reshape(84) * 100
months = []
for j, (a, b) in enumerate(itertools.pairwise(cpi)):
    y, m = divmod(j + 3, 12)
    n = calendar.monthrange(2018 + y, m + 1)[1]
    months.append(a + (2 * np.arange(n) * (b - a) + n) // (2 * n))
bases = np.concatenate(months[:60])[:, None]
strip = np.concatenate(months[60:])
numerators = strip * 100000
half = bases // 2
buf = np.empty((len(bases), len(strip)), dtype=np.int64)


def numpy_kernel():
    np.add(numerators, half, out=buf)
    np.floor_divide(buf, bases, out=buf)
    return buf.sum()


checksum = int(numpy_kernel())
runs = []
for _ in range(11):
    start = time.perf_counter_ns()
    value = numpy_kernel()
    runs.append(f"{time.perf_counter_ns() - start} {value}")
rust = output("target/release/kernel").splitlines()
with source.open() as data:
    clang = output("target/reference", stdin=data).splitlines()
engines = {
    "rust": measure(rust[:11], checksum),
    "clang": measure(clang[:11], checksum),
    "numpy": measure(runs, checksum),
}
for engine in engines.values():
    engine["speedup_rust_over_engine"] = (
        engine["median_ns"] / engines["rust"]["median_ns"]
    )

levels = np.concatenate(months)
forwards = strip / levels[-len(strip) - 365 : -365]
variances = np.convolve(np.diff(np.log(cpi[:60])) ** 2, np.ones(12), "valid")[:, None]


def scipy_kernel():
    z = np.sqrt(variances)
    d = np.log(forwards) / z + z / 2
    return (ndtr(z - d) - forwards * ndtr(-d)).sum()


checksum = round(float(scipy_kernel()) * 1e8)
runs = []
for _ in range(11):
    start = time.perf_counter_ns()
    value = scipy_kernel()
    runs.append(f"{time.perf_counter_ns() - start} {round(float(value) * 1e8)}")
floors = {
    "rust": measure(rust[11:22], checksum),
    "clang": measure(clang[11:], checksum),
    "scipy": measure(runs, checksum),
}
for engine in floors.values():
    engine["speedup_rust_over_engine"] = (
        engine["median_ns"] / floors["rust"]["median_ns"]
    )

# Independent payment-measure computation using covariance of log levels.
x = cpi / 100000
returns = np.diff(np.log(x))
monthly = returns[:72].reshape(-1, 12).mean(axis=0)
expected = list(np.roll(np.exp(monthly - monthly.mean()), 1))
vol = math.sqrt(12 * np.mean(returns**2))
corr = np.array([[1, 0.5, -0.25], [0.5, 1, 0.25], [-0.25, 0.25, 1]])


def g(t, u):
    return vol * np.array([-math.expm1(u - t) / 2, math.expm1((u - t) / 2) * 2 / 3, 1])


def cov(s, t):
    return quad(lambda u: g(s, u) @ corr @ g(t, u), 0, min(s, t))[0]


def drift(t, p):
    def integrand(u):
        return (g(t, u)[0] - g(p, u)[0]) * (corr[0] @ g(t, u))

    return quad(integrand, 0, t)[0]


def growth(t):
    return math.exp(np.interp(t, np.arange(7), np.log(x[:73:12] / x[0])))


def option(f, v, sign):
    z = math.sqrt(v)
    d = math.log(f) / z + z / 2
    return sign * (f * ndtr(sign * d) - ndtr(sign * (d - z)))


adj = math.exp(drift(3, 3.25) - drift(2, 3.25) + cov(2, 2) - cov(2, 3))
v = cov(3, 3) + cov(2, 2) - 2 * cov(2, 3)
f = growth(3) / growth(2) * adj
expected.extend([adj, v, option(f, v, 1), option(f, v, -1)])


def pv(protected, ie=0, real=0):
    times = [3, 3 + 1 / 12]
    a = np.array([0.5 * growth(t) * math.exp(drift(t, 3.25) + ie * t) for t in times])
    second = sum(
        a[i] * a[j] * math.exp(cov(s, t))
        for i, s in enumerate(times)
        for j, t in enumerate(times)
    )
    total = a.sum()
    put = option(total, math.log(second / total**2), -1) if protected else 0
    return math.exp(-3.25 * real) * (total + put)


for protected in [True, True, False]:
    expected.extend(
        [
            pv(protected),
            (pv(protected, 0.0001) - pv(protected, -0.0001)) / 2,
            (pv(protected, 0, -0.0001) - pv(protected, 0, 0.0001)) / 2,
        ]
    )
actual = np.array(rust[22:], dtype=float)
np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-13)
cli = "target/release/inflation"
daily = output(cli, "daily", "2024", "2", *map(str, [cpi[70], cpi[71], cpi[0]]))
ratios = [round(float(line.split(",")[1]) * 100000) for line in daily.splitlines()]
np.testing.assert_array_equal(ratios, (months[70] * 100000 + cpi[0] // 2) // cpi[0])
assert abs(float(output(cli, "floor", str(f), "1", str(v))) - expected[15]) < 1e-13
cpu = (
    output("sysctl", "-n", "machdep.cpu.brand_string")
    if sys.platform == "darwin"
    else platform.processor() or platform.machine()
)
report = {
    "measured_utc": datetime.datetime.now(datetime.UTC).isoformat(),
    "host": platform.platform(),
    "cpu": cpu,
    "rustc": output("rustc", "-V"),
    "clang": output("clang", "--version").splitlines()[0],
    "python": platform.python_version(),
    "numpy": np.__version__,
    "scipy": scipy.__version__,
    "workload": "Rebase daily CPI strip and sum, in process",
    "bases": len(bases),
    "days": len(strip),
    "ratios": buf.size,
    "warmups": 2,
    "runs": 9,
    "parity_count": len(expected),
    "max_abs_error": float(max(abs(actual - expected))),
    "engines": engines,
    "floor_stress": {
        "options": len(strip) * len(variances),
        "checksum_scale": 100000000,
        "engines": floors,
    },
}
Path("benchmarks/results.json").write_text(json.dumps(report, indent=2) + "\n")
for name, result in [*engines.items(), *floors.items()]:
    print(
        name,
        result["median_ns"],
        "ns",
        result["checksum"],
        result["speedup_rust_over_engine"],
    )

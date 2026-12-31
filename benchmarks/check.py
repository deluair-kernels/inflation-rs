"""Same-host floor repricing, full-array parity and independent formula checks."""

import calendar
import csv
import datetime
import hashlib
import io
import itertools
import json
import math
import os
import platform
import shutil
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


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def matrix(path):
    with open(path) as f:
        rows = list(csv.reader(f))
    return np.array([r[0] for r in rows[1:]]), np.array(
        [[np.nan if x == "NA" else float(x) for x in r[1:]] for r in rows[1:]]
    )


def measure(times, prices, baseline):
    assert len(times) == 11 and min(times) > 0
    assert prices.shape == baseline.shape and np.isfinite(prices).all()
    error = float(np.max(np.abs(prices - baseline)))
    checksum = math.fsum(prices.ravel())
    delta = abs(checksum - baseline_sum)
    assert max(error, delta) <= 1e-10, (error, delta)
    return {
        "samples_ns": times[2:],
        "median_ms": statistics.median(times[2:]) / 1e6,
        "checksum": checksum,
        "checksum_abs_diff_vs_scipy": delta,
        "max_abs_diff_vs_scipy": error,
    }


paths = sorted(Path("data").glob("*.csv"))
hashes = {p.name: sha(p) for p in paths}
for digest in hashes.values():
    assert digest in Path("data/MANIFEST.md").read_text()
dates, nominal = matrix("data/sveny.csv")
real_dates, real = matrix("data/tipsy.csv")
np.testing.assert_array_equal(dates, real_dates)
assert np.all(dates[1:] > dates[:-1])
idx, cols = np.nonzero(np.isfinite(nominal + real))
tenor = cols.astype(float) + 2
spread = (nominal[idx, cols] - real[idx, cols]) / 100
fwd = np.exp(spread * tenor)
df = np.exp(-nominal[idx, cols] * tenor / 100)
_, raw = matrix("data/cpi.csv")
cpi = np.rint(raw.ravel() * 1e5).astype(np.int64)
sigmas = np.sqrt(np.convolve(np.diff(np.log(raw.ravel())) ** 2, np.ones(12), "valid"))
n, m = len(fwd), len(sigmas)
assert n >= 100000
workers = min(8, os.cpu_count() or 1)
payload = np.concatenate([fwd, tenor, df, sigmas]).tobytes()
args = [str(n), str(m), str(workers)]
engines = {}
native = {}


def run_native(name, exe):
    lines = subprocess.check_output([exe, *args], input=payload).decode().splitlines()
    native[name] = np.fromfile(f"target/{name}.bin").reshape(m, n)
    return list(map(int, lines[:11])), lines[11:]


rt, rust = run_native("rust", "target/release/kernel")
ct, _ = run_native("clang", "target/reference")
root = np.sqrt(tenor)
scaled = np.log(fwd) / root
prices = np.empty((m, n))
z = np.empty(n)
d = np.empty(n)


def scipy_kernel():
    for s, row in zip(sigmas, prices):
        np.multiply(root, s, out=z)
        np.multiply(scaled, -1 / s, out=d)
        np.multiply(z, 0.5, out=row)
        np.subtract(d, row, out=d)
        np.add(d, z, out=row)
        ndtr(row, out=row)
        ndtr(d, out=d)
        np.multiply(fwd, d, out=d)
        np.subtract(row, d, out=row)
        np.maximum(row, 0, out=row)
        np.multiply(row, df, out=row)


times = []
for _ in range(11):
    start = time.perf_counter_ns()
    scipy_kernel()
    times.append(time.perf_counter_ns() - start)
baseline_sum = math.fsum(prices.ravel())
engines["rust"] = measure(rt, native["rust"], prices)
engines["clang"] = measure(ct, native["clang"], prices)
engines["scipy"] = measure(times, prices, prices)
pair_error = float(np.max(np.abs(native["rust"] - native["clang"])))
assert pair_error <= 1e-10
r_version = None
if shutil.which("Rscript"):
    r_version = output("Rscript", "--version", stderr=subprocess.STDOUT)
    Path("target/input.bin").write_bytes(payload)
    elapsed = output("Rscript", "--vanilla", "benchmarks/reference.R", *args[:2])
    rp = np.fromfile("target/R.bin").reshape(m, n)
    engines["R"] = measure([int(float(t)) for t in elapsed.split()], rp, prices)
for engine in engines.values():
    engine["speedup_rust_over_engine"] = (
        engine["median_ms"] / engines["rust"]["median_ms"]
    )
print(json.dumps(engines, indent=2), flush=True)

cli = "target/release/inflation"
curves = output(cli, "breakeven", "data/sveny.csv", "data/tipsy.csv")
data = list(csv.reader(io.StringIO(curves)))[1:]
np.testing.assert_array_equal([r[0] for r in data], dates[idx])
values = np.array([r[1:] for r in data], dtype=float)
np.testing.assert_array_equal(values[:, 0], tenor)
curve_error = float(
    np.max(np.abs(values[:, 1:] - np.column_stack([spread, np.expm1(spread)])))
)
assert curve_error < 1e-14

months = []
for j, (a, b) in enumerate(itertools.pairwise(cpi)):
    y, month = divmod(j + 3, 12)
    length = calendar.monthrange(2018 + y, month + 1)[1]
    months.append(a + (2 * np.arange(length) * (b - a) + length) // (2 * length))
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


def partial(shift):
    a = 0.5 * x[82] / x[81]
    t = 1 / 12
    b = 0.5 * growth(t) * math.exp(drift(t, 0.25) + shift * t)
    put = (1 - a) * option(b / (1 - a), cov(t, t), -1)
    return a + b + put, put


dirty, put = partial(0)
expected.extend(
    [put, (partial(1e-4)[0] - partial(-1e-4)[0]) / 2, dirty * math.sinh(0.25e-4)]
)
actual = np.array(rust, dtype=float)
np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-13)
cli = "target/release/inflation"
daily = output(cli, "daily", "2024", "2", *map(str, [cpi[70], cpi[71], cpi[0]]))
ratios = [round(float(line.split(",")[1]) * 100000) for line in daily.splitlines()]
np.testing.assert_array_equal(ratios, (months[70] * 100000 + cpi[0] // 2) // cpi[0])
assert abs(float(output(cli, "floor", str(f), "1", str(v))) - expected[15]) < 1e-13

# Dense SVD and sandwich calculations independent of the one-hot Rust path.
ids = np.arange(1, len(x))
design = np.eye(12)[ids % 12]
pinv = np.linalg.pinv(design)
mu = pinv @ returns
resid = returns - design @ mu
h = design @ pinv
center = np.eye(12) - 1 / 12
influence = center @ pinv
years = np.unique(ids // 12)
N, K = design.shape
G = len(years)
se_errors = {}
for method in ["hc0", "hc1", "hc2", "hc3", "crv1", "crv2", "crv3", "hac=12"]:
    if method.startswith("crv"):
        meat = np.zeros((N, N))
        for year in years:
            ix = np.where(ids // 12 == year)[0]
            eig, vec = np.linalg.eigh(np.eye(len(ix)) - h[np.ix_(ix, ix)])
            power = {"crv1": 0, "crv2": -0.5, "crv3": -1}[method]
            score = (vec * eig**power) @ vec.T @ resid[ix]
            meat[np.ix_(ix, ix)] = np.outer(score, score)
        meat *= {
            "crv1": G / (G - 1) * (N - 1) / (N - K),
            "crv2": 1,
            "crv3": (G - 1) / G,
        }[method]
    elif method.startswith("hac"):
        meat = np.outer(resid, resid) * np.maximum(
            0, 1 - np.abs(ids[:, None] - ids) / 13
        )
    else:
        power = {"hc0": 0, "hc1": 0, "hc2": 1, "hc3": 2}[method]
        meat = np.diag(resid**2 / (1 - np.diag(h)) ** power)
        if method == "hc1":
            meat *= N / (N - K)
    se = np.sqrt(np.diag(influence @ meat @ influence.T))
    lines = output(cli, "season", "data/cpi.csv", method, stderr=subprocess.PIPE)
    fitted = np.loadtxt(io.StringIO(lines), delimiter=",", skiprows=1)
    np.testing.assert_allclose(fitted[:, 2], np.exp(center @ mu), rtol=0, atol=1e-13)
    se_errors[method] = float(np.max(np.abs(fitted[:, 3] - se)))
    assert se_errors[method] < 1e-13

with open("data/cpi.csv") as source:
    records = list(csv.DictReader(source))
temp = Path("target/months.json")
temp.write_text(json.dumps(records[::-1]))
bootstrap = output(cli, "season", str(temp), "bootstrap=999", stderr=subprocess.PIPE)
assert bootstrap == output(
    cli, "season", "data/cpi.csv", "bootstrap=999", stderr=subprocess.PIPE
)
schedule = output(cli, "schedule", str(temp), "2024", "2", str(cpi[0]))
assert [float(row[2]) for row in list(csv.reader(io.StringIO(schedule)))[1:]] == [
    v / 1e5 for v in ratios
]
records[70]["level"] = None
temp.write_text(json.dumps(records))
missing = subprocess.run(
    [cli, "schedule", str(temp), "2024", "2", str(cpi[0])],
    check=False,
    capture_output=True,
)
assert missing.returncode == 2 and not missing.stdout
gap = output(cli, "season", str(temp), "hc0", stderr=subprocess.PIPE)
assert (
    sum(int(row[1]) for row in list(csv.reader(io.StringIO(gap)))[1:])
    == len(returns) - 2
)
temp.write_text(json.dumps(records[:12]))
rank = subprocess.run(
    [cli, "season", str(temp), "hc0"], check=False, capture_output=True
)
assert rank.returncode == 2 and b"rank deficient" in rank.stderr

temp.write_text('[{"month":"2018-01","level":247.867,"level":null}]')
duplicate = subprocess.run(
    [cli, "season", str(temp), "hc0"], check=False, capture_output=True
)
assert duplicate.returncode == 2 and b"duplicate column" in duplicate.stderr
cpu = (
    output("sysctl", "-n", "machdep.cpu.brand_string")
    if sys.platform == "darwin"
    else platform.processor() or platform.machine()
)
summary = {}
for t in [2, 5, 10, 20]:
    take = tenor == t
    rates = spread[take] * 100
    sample_dates = dates[idx[take]]
    summary[str(t)] = {
        "observations": len(rates),
        "min_pct": float(rates.min()),
        "min_date": str(sample_dates[rates.argmin()]),
        "mean_pct": float(rates.mean()),
        "max_pct": float(rates.max()),
        "max_date": str(sample_dates[rates.argmax()]),
        "last_pct": float(rates[-1]),
    }

report = {
    "measured_utc": datetime.datetime.now(datetime.UTC).isoformat(),
    "host": platform.platform(),
    "cpu": cpu,
    "logical_cpus": os.cpu_count(),
    "native_workers": workers,
    "rustc": output("rustc", "-V"),
    "rustflags": os.environ["RUSTFLAGS"],
    "clang": output("clang", "--version").splitlines()[0],
    "clang_flags": os.environ["BENCH_CFLAGS"],
    "python": platform.python_version(),
    "numpy": np.__version__,
    "scipy": scipy.__version__,
    "Rscript": r_version or "absent from PATH",
    "data_sha256": hashes,
    "input_native_f64_sha256": hashlib.sha256(payload).hexdigest(),
    "workload": "Discounted unit principal floors, date-tenor nodes x rolling CPI variance stresses",
    "first_date": str(dates[idx[0]]),
    "last_date": str(dates[idx[-1]]),
    "matched_dates": len(np.unique(idx)),
    "matched_nodes": n,
    "scenarios": m,
    "prices": n * m,
    "warmups": 2,
    "runs": 9,
    "engines": engines,
    "max_abs_diff_rust_clang": pair_error,
    "checksum_abs_diff_rust_clang": abs(
        engines["rust"]["checksum"] - engines["clang"]["checksum"]
    ),
    "curve_max_abs_error": curve_error,
    "pricing_checks": len(expected),
    "pricing_max_abs_error": float(max(abs(actual - expected))),
    "seasonal_log_se_max_abs_errors": se_errors,
    "continuous_spreads": summary,
}
assert report["checksum_abs_diff_rust_clang"] <= 1e-10
receipt = Path("benchmarks/results.json")
live = Path("target/results.json")
live.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
if "--record" in sys.argv:
    receipt.write_bytes(live.read_bytes())
else:
    saved = json.loads(receipt.read_text())
    assert saved["data_sha256"] == hashes
    assert abs(saved["engines"]["scipy"]["checksum"] - baseline_sum) < 1e-10
    readme = Path("README.md").read_text()
    for result in saved["engines"].values():
        assert statistics.median(result["samples_ns"]) / 1e6 == result["median_ms"]
        assert (
            result["median_ms"] / saved["engines"]["rust"]["median_ms"]
            == result["speedup_rust_over_engine"]
        )
        assert f"{result['median_ms']:.6f}" in readme
        assert f"{result['speedup_rust_over_engine']:.2f}×" in readme
        assert str(result["checksum"]) in readme
    for record in summary.values():
        for key, value in record.items():
            if key.endswith("_pct"):
                assert f"{value:.4f}" in readme
print(
    f"Verified {n * m:,} prices, {n:,} breakevens and {len(expected)} independent pricing outputs."
)

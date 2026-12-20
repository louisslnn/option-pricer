"""Benchmarks: the optpricer C++ engine vs equivalent NumPy/SciPy and pure-Python code.

Compares the same algorithm, giving the same numbers, implemented three ways:
  1. Black-Scholes closed form on a batch of options (fully vectorizable).
  2. Monte Carlo, 1,000,000 paths (vectorizable, but NumPy must store every path).
  3. Crank-Nicolson finite differences (sequential time stepping: each step depends on the last).
Also reports Monte Carlo efficiency by variance-reduction method and FD cost vs accuracy.

Prints Markdown tables (for the README and NOTES.md) and saves docs/benchmark.png.

`pip install .` builds the C++ code in Release mode (scikit-build-core's default),
so the timings are for optimized code. Results depend on the machine: run it on yours.

Run from the repo root:
    pip install . matplotlib scipy
    python python/benchmarks/benchmark.py
"""
import math
import platform
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import solve_banded
from scipy.special import ndtr

import optpricer as op

S0, K0, R0, SIGMA0, T0 = 100.0, 100.0, 0.05, 0.20, 1.0


def best_time(fn, repeat=5, number=1):
    """Best wall-clock time per call over `repeat` runs (the minimum is the run least
    disturbed by the rest of the machine, as in Python's timeit)."""
    best = float("inf")
    for _ in range(repeat):
        t0 = time.perf_counter()
        for _ in range(number):
            fn()
        best = min(best, (time.perf_counter() - t0) / number)
    return best


# ---------------------------------------------------------------------------
# Reference implementations in NumPy / pure Python
# ---------------------------------------------------------------------------

def bs_call_numpy(S, K, r, sigma, T):
    sqrtT = np.sqrt(T)
    d1 = (np.log(S / K) + (r + 0.5 * sigma**2) * T) / (sigma * sqrtT)
    d2 = d1 - sigma * sqrtT
    return S * ndtr(d1) - K * np.exp(-r * T) * ndtr(d2)


def bs_call_python(S, K, r, sigma, T):
    sqrtT = math.sqrt(T)
    d1 = (math.log(S / K) + (r + 0.5 * sigma * sigma) * T) / (sigma * sqrtT)
    d2 = d1 - sigma * sqrtT
    return S * 0.5 * math.erfc(-d1 / math.sqrt(2.0)) - K * math.exp(-r * T) * 0.5 * math.erfc(-d2 / math.sqrt(2.0))


def mc_call_numpy(S, K, r, sigma, T, n_paths, seed):
    z = np.random.default_rng(seed).standard_normal(n_paths)
    y = np.exp(-r * T) * np.maximum(S * np.exp((r - 0.5 * sigma**2) * T + sigma * np.sqrt(T) * z) - K, 0.0)
    return y.mean(), y.std(ddof=1) / np.sqrt(n_paths)


def fd_put_numpy(S, K, r, sigma, T, M, N):
    """Same Crank-Nicolson scheme (and grid) as optpricer, written with NumPy vectors and
    SciPy's banded solver (LAPACK) for each time step."""
    s_max = max(S, K) * np.exp(4.0 * sigma * np.sqrt(T))
    j0 = int(min(max(1, round(S / s_max * M)), M - 1))
    dS = S / j0
    j = np.arange(M + 1, dtype=float)
    dt = T / N
    a = 0.5 * dt * (sigma**2 * j**2 - r * j)
    b = -dt * (sigma**2 * j**2 + r)
    c = 0.5 * dt * (sigma**2 * j**2 + r * j)
    V = np.maximum(K - j * dS, 0.0)
    for n in range(N):
        theta = 1.0 if n < 2 else 0.5  # Rannacher start
        lower_bc = K * np.exp(-r * (n + 1) * dt)
        ab = np.zeros((3, M - 1))
        ab[0, 1:] = -theta * c[1:M - 1]
        ab[1] = 1.0 - theta * b[1:M]
        ab[2, :-1] = -theta * a[2:M]
        rhs = V[1:M] + (1 - theta) * (a[1:M] * V[:M - 1] + b[1:M] * V[1:M] + c[1:M] * V[2:])
        rhs[0] += theta * a[1] * lower_bc
        V_new = np.empty(M + 1)
        V_new[0], V_new[M] = lower_bc, 0.0
        V_new[1:M] = solve_banded((1, 1), ab, rhs)
        V = V_new
    return V[j0]


# ---------------------------------------------------------------------------
# Benchmarks
# ---------------------------------------------------------------------------

def benchmark_black_scholes(speedups):
    rng = np.random.default_rng(0)
    rows = []
    for n in [1_000, 10_000, 100_000, 1_000_000]:
        S = rng.uniform(50, 150, n)
        K = rng.uniform(50, 150, n)
        r = rng.uniform(0.0, 0.08, n)
        sigma = rng.uniform(0.05, 0.8, n)
        T = rng.uniform(0.05, 5.0, n)
        np.testing.assert_allclose(op.bs_call_price(S, K, r, sigma, T), bs_call_numpy(S, K, r, sigma, T),
                                   rtol=1e-10, atol=1e-12)  # same numbers before timing

        number = max(1, 100_000 // n)
        t_cpp = best_time(lambda: op.bs_call_price(S, K, r, sigma, T), number=number)
        t_np = best_time(lambda: bs_call_numpy(S, K, r, sigma, T), number=number)
        if n <= 100_000:
            t_py = best_time(lambda: [bs_call_python(*x) for x in zip(S, K, r, sigma, T)], repeat=3)
            py_cell, py_ratio = f"{t_py * 1e3:,.1f} ms", f"{t_py / t_cpp:,.0f}x"
            if n == 100_000:
                speedups["Black-Scholes, 100k options\nvs pure-Python loop"] = t_py / t_cpp
        else:
            py_cell, py_ratio = "—", "—"
        if n == 1_000_000:
            speedups["Black-Scholes, 1M options\nvs NumPy + SciPy"] = t_np / t_cpp
        rows.append(f"| {n:,} | {t_cpp * 1e3:,.2f} ms | {t_np * 1e3:,.2f} ms | {py_cell} | {t_np / t_cpp:.2f}x | {py_ratio} |")
    return "\n".join([
        "### 1. Black-Scholes call price on a batch of n options",
        "",
        "| n | optpricer (C++) | NumPy + SciPy | pure-Python loop | C++ speed-up vs NumPy | vs pure Python |",
        "|---|---|---|---|---|---|",
        *rows,
    ])


def benchmark_monte_carlo(speedups):
    n_paths = 1_000_000
    exact = float(op.bs_call_price(S0, K0, R0, SIGMA0, T0))
    t_np = best_time(lambda: mc_call_numpy(S0, K0, R0, SIGMA0, T0, n_paths, 1), repeat=3)
    np_price, np_se = mc_call_numpy(S0, K0, R0, SIGMA0, T0, n_paths, 1)

    vr = op.VarianceReduction
    methods = {"Plain": vr.Plain, "Antithetic": vr.Antithetic,
               "Control variate": vr.ControlVariate, "Antithetic + control variate": vr.AntitheticControlVariate}
    lines = [f"### 2. Monte Carlo, ATM call (S = K = 100, σ = 20%, T = 1), {n_paths:,} paths",
             "", f"Closed form: {exact:.4f}", "",
             "| Implementation | Time | Paths / second | Price ± SE | Variance reduction | Efficiency (variance reduction per unit of time) |",
             "|---|---|---|---|---|---|",
             f"| NumPy, plain | {t_np * 1e3:,.0f} ms | {n_paths / t_np / 1e6:,.1f} M | {np_price:.4f} ± {np_se:.4f} | — | — |"]
    t_plain = se_plain = None
    for label, method in methods.items():
        t = best_time(lambda: op.mc_european_price(S0, K0, R0, SIGMA0, T0, op.OptionType.Call, n_paths, 1, method), repeat=3)
        res = op.mc_european_price(S0, K0, R0, SIGMA0, T0, op.OptionType.Call, n_paths, 1, method)
        if t_plain is None:
            t_plain, se_plain = t, res.std_error
            speedups["Monte Carlo, 1M paths\nvs NumPy (plain)"] = t_np / t
        factor = (se_plain / res.std_error) ** 2
        lines.append(f"| optpricer, {label.lower()} | {t * 1e3:,.0f} ms | {n_paths / t / 1e6:,.1f} M | "
                     f"{res.price:.4f} ± {res.std_error:.4f} | {factor:.1f}x | {factor * t_plain / t:.1f}x |")
    return "\n".join(lines)


def benchmark_finite_differences(speedups):
    exact = float(op.bs_put_price(S0, K0, R0, SIGMA0, T0))
    PUT, EU, AM, CN = op.OptionType.Put, op.ExerciseStyle.European, op.ExerciseStyle.American, op.FdScheme.CrankNicolson
    lines = ["### 3. Finite differences (Crank-Nicolson, M x M grid), put S = K = 100, σ = 20%, T = 1", "",
             "| Grid | optpricer (C++) | NumPy + SciPy (same scheme) | C++ speed-up | Error vs Black-Scholes | American put (C++) |",
             "|---|---|---|---|---|---|"]
    for m in [100, 200, 400, 800, 1600]:
        res = op.fd_price(S0, K0, R0, SIGMA0, T0, PUT, EU, CN, m, m)
        np.testing.assert_allclose(res.price, fd_put_numpy(S0, K0, R0, SIGMA0, T0, m, m), rtol=1e-10)
        t_cpp = best_time(lambda: op.fd_price(S0, K0, R0, SIGMA0, T0, PUT, EU, CN, m, m), repeat=3)
        t_np = best_time(lambda: fd_put_numpy(S0, K0, R0, SIGMA0, T0, m, m), repeat=3)
        am = op.fd_price(S0, K0, R0, SIGMA0, T0, PUT, AM, CN, m, m).price
        if m == 200:
            speedups["Finite differences, 200x200\nvs NumPy + SciPy"] = t_np / t_cpp
        if m == 800:
            speedups["Finite differences, 800x800\nvs NumPy + SciPy"] = t_np / t_cpp
        lines.append(f"| {m} x {m} | {t_cpp * 1e3:,.2f} ms | {t_np * 1e3:,.1f} ms | {t_np / t_cpp:.1f}x | "
                     f"{abs(res.price - exact):.1e} | {am:.4f} |")
    return "\n".join(lines)


def plot_speedups(speedups, out_path: Path):
    labels, values = list(speedups), list(speedups.values())
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    colors = ["tab:green" if v >= 1 else "tab:red" for v in values]
    ax.barh(labels[::-1], values[::-1], color=colors[::-1])
    ax.axvline(1.0, color="black", lw=0.8)
    ax.set_xscale("log")
    for y, v in enumerate(values[::-1]):
        ax.text(v * 1.08, y, f"{v:.1f}x", va="center", fontsize=8)
    ax.set_xlabel("C++ speed-up (log scale; < 1 means the alternative is faster)")
    ax.set_title("optpricer (C++) vs the same algorithm in NumPy/SciPy or pure Python", fontsize=10)
    ax.tick_params(axis="y", labelsize=8)
    ax.set_xlim(0.2, max(values) * 3)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)


if __name__ == "__main__":
    print(f"Machine: {platform.platform()} ({platform.machine()}), Python {platform.python_version()}, "
          f"NumPy {np.__version__}\n")
    speedups = {}
    print(benchmark_black_scholes(speedups), "\n")
    print(benchmark_monte_carlo(speedups), "\n")
    print(benchmark_finite_differences(speedups), "\n")
    plot_speedups(speedups, Path("docs/benchmark.png"))
    print("Saved docs/benchmark.png")
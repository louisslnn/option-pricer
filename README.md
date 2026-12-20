# Option Pricer

[![CI](https://github.com/louisslnn/option-pricer/actions/workflows/ci.yml/badge.svg)](https://github.com/louisslnn/option-pricer/actions/workflows/ci.yml)

A C++17 option pricing library with Python bindings, built from scratch as a project in derivatives pricing and numerical methods. It prices the same products three independent ways (Black-Scholes closed form, Monte Carlo simulation and finite differences), checks every method against the others and against QuantLib, and exposes the engine to Python and NumPy through pybind11.

## Features

- **Black-Scholes closed form:** European call and put prices and all five Greeks (delta, gamma, vega, theta, rho). Normal CDF computed with `erfc` for full precision in the tails.
- **Monte Carlo:** exact simulation of risk-neutral GBM, with a standard error on every price and three variance-reduction methods: antithetic variates, control variates (discounted terminal price), and both combined. Up to ~500x variance reduction at equal cost.
- **Finite differences:** the Black-Scholes PDE solved on a grid with explicit, implicit or Crank-Nicolson time stepping (with Rannacher smoothing), for **European and American** options, with delta and gamma read off the grid.
- **Python package:** every function callable from Python. Closed-form functions accept NumPy arrays with broadcasting, and the loop runs in C++. C++ exceptions arrive as Python `ValueError`.
- **Validation:** 55 C++ tests (Catch2) and 79 Python tests (pytest): textbook reference values, put-call parity, no-arbitrage bounds, finite-difference checks of every Greek, the PDE itself, SciPy (to 1e-10) and QuantLib (European to 1e-8, American put to 1e-3).
- **CI:** GitHub Actions builds and tests on Linux (GCC), macOS (Apple Clang) and Windows (MSVC), runs the C++ tests under AddressSanitizer and UndefinedBehaviorSanitizer, and tests the Python package on Python 3.10 and 3.13.

## Quick start

### Python

```bash
git clone https://github.com/louisslnn/option-pricer.git
cd option-pricer
pip install .            # compiles the C++ engine (Release) and installs the optpricer package
```

```python
import numpy as np
import optpricer as op

# Closed form: Hull's worked example (S=42, K=40, r=10%, sigma=20%, T=0.5)
op.bs_call_price(S=42.0, K=40.0, r=0.10, sigma=0.20, T=0.5)              # 4.7594

# 1,000 strikes in one call; broadcasting gives whole surfaces
strikes = np.linspace(50.0, 150.0, 1000)
prices = op.bs_call_price(100.0, strikes, 0.05, 0.20, 1.0)               # shape (1000,)
T = np.array([0.25, 0.5, 1.0, 2.0])[:, None]
vega_surface = op.bs_vega(100.0, strikes[None, :], 0.05, 0.20, T)        # shape (4, 1000)

# Monte Carlo with both variance-reduction methods
op.mc_european_price(42.0, 40.0, 0.10, 0.20, 0.5, op.OptionType.Call,
                     n_paths=100_000, seed=42,
                     variance_reduction=op.VarianceReduction.AntitheticControlVariate)
# McResult(price=4.759..., std_error=0.0013...)

# American put by finite differences (no closed form exists)
op.fd_price(50.0, 50.0, 0.10, 0.40, 5 / 12, op.OptionType.Put,
            exercise=op.ExerciseStyle.American)
# FdResult(price=4.2829..., delta=-0.4140..., gamma=0.0334...)
```

### C++

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure   # 55 tests
./build/option_pricer                        # demo app
```

```cpp
#include <iostream>
#include <optpricer/black_scholes.hpp>
#include <optpricer/finite_difference.hpp>
#include <optpricer/monte_carlo.hpp>

int main() {
    using namespace optpricer;
    const double S = 42.0, K = 40.0, r = 0.10, sigma = 0.20, T = 0.5;

    std::cout << "Closed form:    " << bs_call_price(S, K, r, sigma, T) << '\n';

    const McResult mc = mc_european_price(S, K, r, sigma, T, OptionType::Call, 100000, 42,
                                          VarianceReduction::AntitheticControlVariate);
    std::cout << "Monte Carlo:    " << mc.price << " +/- " << mc.std_error << '\n';

    const FdResult fd = fd_price(S, K, r, sigma, T, OptionType::Call, ExerciseStyle::European,
                                 FdScheme::CrankNicolson, 400, 400);
    std::cout << "Finite diff.:   " << fd.price << " (delta " << fd.delta << ")\n";
}
```

### Tests

```bash
pip install ".[test]"    # pytest, SciPy, QuantLib
pytest -v                # 79 tests
```

### Conventions

| Input | Meaning | Units |
|---|---|---|
| `S` | spot price of the underlying | currency |
| `K` | strike | currency |
| `r` | risk-free rate, continuously compounded | per year (0.05 = 5%) |
| `sigma` | volatility | annualized (0.20 = 20%) |
| `T` | time to maturity | years |

Greeks are in mathematical units: vega and rho per 1.00 change in σ or r (divide by 100 for one vol point or 1%), theta per year (divide by 365 for one calendar day). The underlying pays no dividends. Invalid inputs (S, K, σ or T ≤ 0) throw `std::invalid_argument` in C++ and raise `ValueError` in Python; negative rates are allowed.

## Results

### Monte Carlo convergence

![Monte Carlo convergence](docs/mc_convergence.png)

Every method converges at the same 1/√N rate; variance reduction lowers the constant. The reported standard errors (dashed) match the actual errors against the closed form (solid). Variance-reduction factor at equal cost (100,000 paths), calls:

| Case | Antithetic | Control variate | Both |
|---|---|---|---|
| OTM (S = 80, K = 100) | 1.1x | 2.0x | 30x |
| ATM (S = K = 100) | 2.0x | 7.0x | 29x |
| ITM (S = 120, K = 100) | 6.8x | 40x | 520x |

### Finite differences

![Finite-difference convergence and American put](docs/fd_convergence.png)

Left: Crank-Nicolson converges at second order (slope −2); implicit is first order in time; explicit is accurate only because its stability condition forces tiny time steps (25,601 steps at M = 800, against 800 for Crank-Nicolson). Right: the American put lies on its payoff below the early-exercise boundary (S ≈ 69 here) and above the European put everywhere.

American put vs QuantLib (optpricer: Crank-Nicolson 800 x 800; QuantLib: FD engine 2000 x 2000):

| S | K | r | σ | T | European | optpricer American | QuantLib American |
|---|---|---|---|---|---|---|---|
| 50 | 50 | 10% | 40% | 5 months | 4.0752 | 4.2828 | 4.2831 |
| 100 | 100 | 5% | 20% | 1 year | 5.5735 | 6.0893 | 6.0901 |
| 90 | 100 | 5% | 30% | 1 year | 13.7840 | 14.7049 | 14.7059 |
| 110 | 100 | 3% | 25% | 2 years | 7.7557 | 8.1493 | 8.1500 |

### Benchmarks

![Benchmarks](docs/benchmark.png)

The same algorithm, giving the same numbers, in C++ (optpricer) and in NumPy/SciPy or pure Python:

| Workload | optpricer (C++) | Alternative | C++ speed-up |
|---|---|---|---|
| Black-Scholes, 100,000 options | 4.9 ms | pure-Python loop: 81 ms | **17x** |
| Black-Scholes, 1,000,000 options | 59 ms | NumPy + SciPy: 40 ms | 0.7x |
| Monte Carlo, 1,000,000 paths | 29 ms | NumPy: 15 ms | 0.5x |
| Finite differences, 200 x 200 | 0.36 ms | NumPy + SciPy: 6.0 ms | **16x** |
| Finite differences, 800 x 800 | 5.8 ms | NumPy + SciPy: 37 ms | **6x** |

Measured on a Linux x86-64 machine (Python 3.13, NumPy 2.5); run `python python/benchmarks/benchmark.py` to reproduce on yours. What the numbers say:
- **When the work vectorizes completely** (a closed form over an array, or one-step Monte Carlo), NumPy already runs compiled, SIMD-optimized loops, so C++ has no structural advantage. NumPy's normal generator is also faster than `std::normal_distribution`. C++ still uses constant memory for Monte Carlo, where NumPy stores every path.
- **When each step depends on the previous one** (finite-difference time stepping), NumPy pays Python's per-step overhead and C++ wins by 4x to 27x.
- Against plain Python loops, C++ is 13x to 20x faster.

## Project layout

```
option-pricer/
├── CMakeLists.txt
├── pyproject.toml              Python package build (scikit-build-core + pybind11)
├── include/optpricer/          public headers
│   ├── black_scholes.hpp       closed-form prices and Greeks
│   ├── monte_carlo.hpp         Monte Carlo pricer and variance reduction
│   ├── finite_difference.hpp   PDE solver, European and American
│   ├── normal.hpp              standard normal pdf and cdf
│   ├── option_type.hpp
│   └── version.hpp
├── src/                        library implementation
├── apps/main.cpp               demo executable
├── python/
│   ├── bindings.cpp            pybind11 module (optpricer._core)
│   ├── optpricer/              Python package
│   ├── examples/               convergence studies (produce docs/*.png)
│   └── benchmarks/             C++ vs NumPy benchmarks
├── tests/                      Catch2 tests
│   └── python/                 pytest tests
├── docs/                       figures
├── .github/workflows/ci.yml    GitHub Actions
├── NOTES.md                    derivations, design decisions, results
└── LICENSE
```

## Possible extensions

- Dividend yield q throughout (closed form, Monte Carlo drift, PDE coefficients).
- PSOR for American options (exact early-exercise constraint at each step, instead of projection).
- Path-dependent payoffs in Monte Carlo (Asian, barrier), where no closed form exists.
- Multithreaded batch pricing and Monte Carlo (the GIL is already released).
- Implied volatility by Newton's method using vega.

## License

MIT. See [LICENSE](LICENSE).
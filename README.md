# Option Pricer

A C++17 library for pricing equity options, built from scratch as a learning project in derivatives pricing and numerical methods. The goal is to price the same products three ways (closed form, Monte Carlo simulation and finite differences), validate each method against the others and against QuantLib, and expose the engine to Python and NumPy through pybind11.

**Status: Phase 3 complete.** The Black-Scholes closed-form engine (European call and put prices with all five Greeks) is implemented in C++, tested with Catch2, and callable from Python with NumPy vectorization. Prices and Greeks match QuantLib to 1e-8. Next up: Monte Carlo (Phase 4).

## Features

### Implemented
- **Black-Scholes closed form:** European call and put prices on a non-dividend-paying stock.
- **All five Greeks:** delta, gamma, vega, theta and rho, for calls and puts.
- **Accurate normal distribution:** N(x) computed with `std::erfc`, so the tails keep full precision; put-side Greeks written as `-N(-x)` instead of `N(x) - 1` to avoid cancellation.
- **Input validation:** non-positive spot, strike, volatility or maturity throws `std::invalid_argument`.
- **Python bindings:** pybind11 + scikit-build-core package. Every function accepts scalars or NumPy arrays (with broadcasting), and the loop runs in C++. Invalid inputs raise `ValueError`.
- **C++ tests (Catch2, 28 tests):** reference values from Hull, put-call parity, no-arbitrage bounds, finite-difference ("bump and reprice") checks on every Greek, and a check that price and Greeks satisfy the Black-Scholes PDE.
- **Python tests (pytest, 59 tests):** vectorization and broadcasting, error handling, and agreement with an independent SciPy implementation (1e-10) and with QuantLib (1e-8).

### Planned
- **Monte Carlo engine:** risk-neutral GBM simulation with confidence intervals, antithetic and control variates, convergence analysis.
- **Finite-difference solver:** explicit and Crank-Nicolson schemes for European options, plus American puts with early exercise.
- **Benchmarks and CI:** C++ vs NumPy performance comparison, GitHub Actions running the tests on every push.

## Build and test

Requirements: CMake 3.16 or later and a C++17 compiler (Clang, GCC or MSVC). Catch2 is downloaded automatically at configure time.

```bash
git clone https://github.com/louisslnn/option-pricer.git
cd option-pricer

cmake -S . -B build              # configure (Debug by default with most tools)
cmake --build build              # compile the library, demo app and tests
ctest --test-dir build --output-on-failure   # run the test suite

./build/option_pricer            # run the demo app
```

For benchmarking, use an optimized build:

```bash
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release
cmake --build build-release
```

### Python package

```bash
pip install .                          # builds the C++ engine and installs the optpricer package
pip install pytest scipy QuantLib      # test dependencies
pytest -v                              # runs tests/python
```

## Usage

### Python

```python
import numpy as np
import optpricer

# One option: Hull's worked example
optpricer.bs_call_price(S=42.0, K=40.0, r=0.10, sigma=0.20, T=0.5)     # ~4.76

# 1,000 strikes in one call (the loop runs in C++)
strikes = np.linspace(50.0, 150.0, 1000)
prices = optpricer.bs_call_price(100.0, strikes, 0.05, 0.20, 1.0)       # shape (1000,)

# A strike x maturity surface through NumPy broadcasting
T = np.array([0.25, 0.5, 1.0, 2.0])[:, None]
K = np.linspace(80.0, 120.0, 9)[None, :]
vega_surface = optpricer.bs_vega(100.0, K, 0.03, 0.25, T)               # shape (4, 9)
```

### C++

```cpp
#include <iostream>
#include <optpricer/black_scholes.hpp>

int main() {
    // Hull's worked example: S = 42, K = 40, r = 10%, sigma = 20%, T = 0.5 years
    const double S = 42.0, K = 40.0, r = 0.10, sigma = 0.20, T = 0.5;

    std::cout << "Call:  " << optpricer::bs_call_price(S, K, r, sigma, T) << '\n'   // ~4.76
              << "Put:   " << optpricer::bs_put_price(S, K, r, sigma, T)  << '\n'   // ~0.81
              << "Delta: " << optpricer::bs_call_delta(S, K, r, sigma, T) << '\n';
}
```

### Conventions
| Input | Meaning | Units |
|---|---|---|
| `S` | spot price of the underlying | currency |
| `K` | strike | currency |
| `r` | risk-free rate, continuously compounded | per year (0.05 = 5%) |
| `sigma` | volatility | annualized (0.20 = 20%) |
| `T` | time to maturity | years |

Greeks are returned in their mathematical units: vega per 1.00 change in volatility (divide by 100 for one vol point), rho per 1.00 change in rate (divide by 100 for 1%), theta per year (divide by 365 for one calendar day).

## Validation

| Check | What it guards against |
|---|---|
| Hull's worked examples (prices and Greeks) | wrong formulas |
| Put-call parity on a grid of inputs | inconsistent call and put implementations |
| No-arbitrage bounds and monotonicity | prices outside what markets allow |
| Finite-difference checks on delta, gamma, vega, theta and rho | analytic Greeks that do not match the price function |
| Black-Scholes PDE: Θ + ½σ²S²Γ + rSΔ − rV = 0 | any inconsistency between price, delta, gamma and theta |
| Tail accuracy of N(x) | precision loss far out of the money |
| Invalid inputs throw (`std::invalid_argument` in C++, `ValueError` in Python) | silent NaN or division by zero |
| Independent SciPy implementation, 2,000 random inputs (1e-10) | errors in the C++ code or the bindings |
| QuantLib `AnalyticEuropeanEngine`: price and all Greeks, calls and puts (1e-8) | disagreement with the industry-standard library |

## Project layout

```
option-pricer/
├── CMakeLists.txt
├── pyproject.toml         Python package build (scikit-build-core + pybind11)
├── include/optpricer/     public headers (normal.hpp, black_scholes.hpp, version.hpp)
├── src/                   library implementation
├── apps/main.cpp          small demo executable
├── python/
│   ├── bindings.cpp       pybind11 module (optpricer._core)
│   └── optpricer/         Python package
├── tests/                 Catch2 unit tests
│   └── python/            pytest tests for the bindings
├── NOTES.md               derivations, design decisions and results
└── LICENSE
```

## License

MIT. See [LICENSE](LICENSE).
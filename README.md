# Option Pricer

A C++17 library for pricing equity options, built from scratch as a learning project in derivatives pricing and numerical methods. The goal is to price the same products three ways (closed form, Monte Carlo simulation and finite differences), validate each method against the others and against QuantLib, and expose the engine to Python and NumPy through pybind11.

**Status: Phase 2 complete.** The Black-Scholes closed-form engine is implemented and tested: European call and put prices with all five Greeks, input validation, and a 28-test Catch2 suite. Next up: Python bindings (Phase 3).

## Features

### Implemented
- **Black-Scholes closed form:** European call and put prices on a non-dividend-paying stock.
- **All five Greeks:** delta, gamma, vega, theta and rho, for calls and puts.
- **Accurate normal distribution:** N(x) computed with `std::erfc`, so the tails keep full precision; put-side Greeks written as `-N(-x)` instead of `N(x) - 1` to avoid cancellation.
- **Input validation:** non-positive spot, strike, volatility or maturity throws `std::invalid_argument`.
- **Unit tests (Catch2):** reference values from Hull, put-call parity, no-arbitrage bounds, finite-difference ("bump and reprice") checks on every Greek, and a check that price and Greeks satisfy the Black-Scholes PDE.

### Planned
- **Python bindings:** pybind11 + scikit-build-core package with NumPy-vectorized pricing, validated against QuantLib.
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

## Usage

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
| Invalid inputs throw | silent NaN or division by zero |

## Project layout

```
option-pricer/
├── CMakeLists.txt
├── include/optpricer/     public headers (normal.hpp, black_scholes.hpp, version.hpp)
├── src/                   library implementation
├── apps/main.cpp          small demo executable
├── tests/                 Catch2 unit tests
├── python/                Python bindings (Phase 3)
├── NOTES.md               derivations, design decisions and results
└── LICENSE
```

## License

MIT. See [LICENSE](LICENSE).
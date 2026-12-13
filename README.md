# Option Pricer

A C++17 library for pricing European options, plus American puts via finite differences, with Python bindings so the pricing engine can be called directly from Python and NumPy. It is a learning project focused on derivatives pricing and numerical methods: it implements the same products three ways (closed form, Monte Carlo simulation and finite differences) and validates each method against the others and against QuantLib. **Status: Phase 0.** The project skeleton is in place (CMake build, library and executable targets, compiler warnings enabled), and no pricing functionality is implemented yet.

## Planned features

- **Black-Scholes closed form:** European call and put prices with all five Greeks (delta, gamma, vega, theta, rho), covered by C++ unit tests (reference values, put-call parity, finite-difference Greek checks, edge cases)
- **Python bindings:** pybind11 + scikit-build-core package with NumPy-vectorized pricing, validated against QuantLib
- **Monte Carlo engine:** risk-neutral GBM simulation with confidence intervals, antithetic and control variates, convergence analysis
- **Finite-difference solver:** explicit and Crank-Nicolson schemes for European options, plus American puts with early exercise
- **Benchmarks and CI:** C++ vs NumPy performance comparison, GitHub Actions running the tests on every push

MIT License
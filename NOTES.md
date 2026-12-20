# C++ Option Pricer — Notes

My interview-prep notebook. Every derivation, design decision and key result goes here.

---

## 1. Model assumptions

The Black-Scholes world:
- The stock follows geometric Brownian motion with constant drift μ and constant volatility σ.
- The risk-free rate r is constant, and you can borrow and lend at r.
- Trading is continuous, with no transaction costs or taxes, and assets are infinitely divisible.
- Short selling is allowed.
- The stock pays no dividends (for now; a continuous dividend yield q is an easy extension).
- There is no arbitrage.

Where it breaks in practice, and what desks do about it:
- **Volatility is not constant.** Implied volatility varies with strike and maturity (the smile/skew), so desks quote options in implied vol and use local or stochastic volatility models to price exotics consistently.
- **Prices jump.** GBM has continuous paths and thin tails; real returns have jumps and fat tails, which is one reason out-of-the-money puts trade at higher implied vols.
- **Hedging is discrete and costly.** Rebalancing continuously is impossible; discrete hedging leaves a hedging error that grows with gamma, and transaction costs make every rebalance expensive.
- **Rates are not constant.** Matters most for long-dated options (rho).

---

## 2. Black-Scholes derivation

### 2.1 Itô's lemma

Stock model (GBM):
$$dS_t = \mu S_t\,dt + \sigma S_t\,dW_t$$

Itô's lemma for a smooth f(t, S):
$$df = \left(\frac{\partial f}{\partial t} + \mu S\frac{\partial f}{\partial S} + \tfrac12\sigma^2S^2\frac{\partial^2 f}{\partial S^2}\right)dt + \sigma S\frac{\partial f}{\partial S}\,dW$$

Why the extra ½σ²S² f'' term: in a Taylor expansion the second-order term is ½ f''(S)(dS)². In ordinary calculus (dt)² → 0 so it vanishes, but for Brownian motion **(dW)² = dt** (quadratic variation), so (dS)² = σ²S² dt is first order and survives.

Applied to f = ln S (∂f/∂t = 0, ∂f/∂S = 1/S, ∂²f/∂S² = −1/S²):
$$d(\ln S) = \left(\mu - \tfrac12\sigma^2\right)dt + \sigma\,dW$$

Integrating from 0 to T (W₀ = 0):
$$S_T = S_0\exp\!\left(\left(\mu - \tfrac12\sigma^2\right)T + \sigma W_T\right), \qquad W_T \sim N(0, T)$$

So ln S_T is normal and S_T is lognormal. This is the formula the Monte Carlo engine will simulate (with W_T = √T·Z).

Why the drift of ln S is μ − ½σ² while E[S_T] = S₀e^{μT}: exp is convex, so by Jensen E[e^X] > e^{E[X]}. The −½σ² exactly compensates the convexity, so the *median* of S_T grows at μ − ½σ² while the *mean* grows at μ.

### 2.2 Delta-hedging argument and the PDE

1. Option price V(t, S). By Itô:
   $$dV = \left(V_t + \mu S V_S + \tfrac12\sigma^2S^2V_{SS}\right)dt + \sigma S V_S\,dW$$
2. Portfolio: long one option, short Δ shares, Π = V − ΔS, so dΠ = dV − Δ dS (Δ held fixed over dt, self-financing).
3. Sorting the terms:
   - dt bin: V_t + μSV_S + ½σ²S²V_SS − ΔμS
   - dW bin: σS(V_S − Δ)
4. Choose **Δ = ∂V/∂S** to kill the dW term: the portfolio is now riskless over dt. The μ terms cancel as well:
   $$d\Pi = \left(V_t + \tfrac12\sigma^2S^2V_{SS}\right)dt$$
5. No arbitrage: a riskless portfolio must earn the risk-free rate, dΠ = rΠ dt = r(V − SV_S)dt. If it earned more, borrow at r and buy the portfolio; if less, short it and lend at r. Either way, a riskless profit.
6. Equating the two expressions:
   $$\boxed{\frac{\partial V}{\partial t} + \tfrac12\sigma^2S^2\frac{\partial^2 V}{\partial S^2} + rS\frac{\partial V}{\partial S} - rV = 0}$$

Key points:
- **μ disappears.** The price does not depend on the expected return of the stock, which nobody can estimate reliably. Two investors who disagree about μ still agree on the option price, because the option can be replicated.
- **The PDE does not know what product it prices.** Every derivative on S satisfies it; the terminal condition picks the product: V(T, S) = max(S − K, 0) for a call, max(K − S, 0) for a put.
- **r appears where μ was.** It is as if the stock grew at r. That is risk-neutral pricing (the measure Q).

### 2.3 Closed-form solution

Risk-neutral pricing (Feynman–Kac links this expectation to the PDE):
$$C = e^{-rT}\,\mathbb{E}^{\mathbb{Q}}\!\left[(S_T - K)^+\right], \qquad S_T = S_0\exp\!\left(\left(r - \tfrac12\sigma^2\right)T + \sigma\sqrt{T}Z\right), \; Z\sim N(0,1)$$

Steps:
1. **Exercise region.** S_T > K ⇔ Z > −d₂, with
   $$d_2 = \frac{\ln(S_0/K) + (r - \tfrac12\sigma^2)T}{\sigma\sqrt{T}}$$
   Sanity check: deep in the money (S₀ ≫ K) the threshold −d₂ is very negative, so the option is almost always exercised.
2. **Split.** E[(S_T − K)·1{S_T > K}] = E[S_T·1{S_T > K}] − K·P(S_T > K).
3. **Second term.** P(Z > −d₂) = 1 − N(−d₂) = N(d₂), using N(−x) = 1 − N(x).
4. **First term.** Write it as an integral over z > −d₂, pull out S₀e^{rT}, and complete the square: −½σ²T + σ√T z − ½z² = −½(z − σ√T)². Substituting u = z − σ√T moves the lower limit to −d₁, with d₁ = d₂ + σ√T, so the term is S₀e^{rT}N(d₁).
5. **Combine and discount:**
   $$\boxed{C = S_0N(d_1) - Ke^{-rT}N(d_2)}, \qquad d_1 = \frac{\ln(S_0/K) + (r + \tfrac12\sigma^2)T}{\sigma\sqrt{T}}, \quad d_2 = d_1 - \sigma\sqrt{T}$$

Interpretation:
- **N(d₂)** is the risk-neutral probability that the call finishes in the money, so Ke^{−rT}N(d₂) is the present value of the strike you expect to pay.
- **N(d₁)** is the call's delta, so S₀N(d₁) is the value of the shares held in the replicating portfolio.

### 2.4 Put-call parity

A call minus a put pays (S_T − K)⁺ − (K − S_T)⁺ = S_T − K, the payoff of a forward. With no arbitrage, the two must cost the same today:
$$C - P = S_0 - Ke^{-rT}$$
This holds in any model, not just Black-Scholes.

Solving for P and using 1 − N(x) = N(−x):
$$\boxed{P = Ke^{-rT}N(-d_2) - S_0N(-d_1)}$$

Sanity checks I used (they became unit tests):
- Deep OTM put (S₀ ≫ K): N(−d₁), N(−d₂) → 0, so P → 0. A sign error gave −2Ke^{−rT} here, which is impossible.
- T → 0 with S₀ ≠ K: prices tend to the intrinsic value.

---

## 3. Greeks

The identity that makes every derivation short (φ = standard normal density):
$$S_0\,\varphi(d_1) = Ke^{-rT}\varphi(d_2)$$
When differentiating C, the terms coming from ∂d₁ and ∂d₂ always combine into [S₀φ(d₁) − Ke^{−rT}φ(d₂)] × (something), which is zero.

| Greek | Call | Put | Intuition |
|-------|------|-----|-----------|
| Delta Δ = ∂V/∂S | N(d₁) | −N(−d₁) | Hedge ratio: shares to hold per option. Call in [0, 1], put in [−1, 0]. |
| Gamma Γ = ∂²V/∂S² | φ(d₁) / (Sσ√T) | same | How fast delta changes, so how often the hedge must be rebalanced. Always positive (price is convex in S); largest at the money near expiry. |
| Vega = ∂V/∂σ | Sφ(d₁)√T | same | Sensitivity to volatility. Always positive: more uncertainty makes the option more valuable. |
| Theta Θ = ∂V/∂t | −σSφ(d₁)/(2√T) − rKe^{−rT}N(d₂) | −σSφ(d₁)/(2√T) + rKe^{−rT}N(−d₂) | Time decay. Call theta always negative (no dividends); a deep ITM European put can have positive theta. |
| Rho ρ = ∂V/∂r | TKe^{−rT}N(d₂) | −TKe^{−rT}N(−d₂) | Higher rates make the deferred strike payment cheaper: good for calls, bad for puts. |

Relationships worth remembering:
- From parity: Δ_call − Δ_put = 1, Γ and vega are the same for calls and puts, ρ_call − ρ_put = TKe^{−rT}, Θ_call − Θ_put = −rKe^{−rT}.
- **Vega = Γ·S²·σ·T**: long gamma and long vega go together ("long vol").
- **The PDE links them:** Θ + ½σ²S²Γ + rSΔ − rV = 0. For a delta-hedged position (Δ term removed), Θ ≈ −½σ²S²Γ: being long gamma costs you theta every day. This is the gamma-theta trade-off.

Theta sign convention: θ = ∂V/∂t with t calendar time. The code takes T = time to maturity, which shrinks as t grows, so θ = −∂V/∂T.

Units (the code returns the mathematical definitions):
- Vega per 1.00 change in σ (100 vol points). Desks quote per vol point: divide by 100.
- Rho per 1.00 change in r. Per 1% move: divide by 100.
- Theta per year. Per calendar day: divide by 365.

---

## 4. Numerical methods

### 4.1 Normal CDF implementation

- φ(x) = e^{−x²/2}/√(2π).
- N(x) = ½·erfc(−x/√2), using `std::erfc`.

Why erfc and not ½(1 + erf(x/√2)): for large negative x, erf is extremely close to −1, and 1 + erf subtracts two nearly equal numbers (catastrophic cancellation), which wipes out most of the significant digits. erfc computes the small tail probability directly. Test: N(−8) ≈ 6.22e-16 matches SciPy to a relative error below 1e-10.

The same idea in the Greeks:
- Put delta as −N(−d₁), not N(d₁) − 1. At S = 1000, K = 100, N(d₁) rounds to exactly 1.0 in double, so N(d₁) − 1 returns exactly 0, while −N(−d₁) still returns the correct tiny negative number.
- Put rho as −TKe^{−rT}N(−d₂) and put price with N(−d₁), N(−d₂) for the same reason.

### 4.2 Monte Carlo

**Estimator.** A European payoff depends only on S_T, which under the risk-neutral measure has the exact solution from §2.1 with μ replaced by r:
$$S_T^{(i)} = S_0\exp\!\left(\left(r - \tfrac12\sigma^2\right)T + \sigma\sqrt{T}Z_i\right), \qquad Y_i = e^{-rT}\,\text{payoff}(S_T^{(i)})$$
No time-stepping is needed (and so no discretisation bias). The price estimate is the sample mean Ȳ.

**Error.** By the central limit theorem, Ȳ is approximately normal with standard error SE = s/√N (s = sample standard deviation of the Yᵢ); 95% confidence interval Ȳ ± 1.96·SE. The error shrinks like **1/√N whatever the dimension**: 4x more paths only halves it. Variance reduction lowers the constant s, not the rate.

**Implementation details.**
- Running sums of Y and Y² instead of storing all payoffs (constant memory). The variance s² = (ΣY² − NȲ²)/(N − 1) subtracts two large numbers, so it is clamped at 0 before the square root; Welford's algorithm would avoid the cancellation altogether.
- RNG: `std::mt19937_64` seeded by the caller (reproducible), `std::normal_distribution`. Caveat: the standard does not specify the algorithm behind `normal_distribution`, so the same seed gives different numbers on libc++ (macOS) and libstdc++ (Linux). Tests are therefore statistical ("within 4 SE of the closed form"), never hard-coded MC values.

**Antithetic variates.** Pair each Z with −Z and use the pair average as one sample:
$$\text{Var}\!\left(\tfrac{Y^+ + Y^-}{2}\right) = \tfrac12\left(\text{Var}(Y) + \text{Cov}(Y^+, Y^-)\right)$$
For a payoff monotone in Z (calls, puts), Y(Z) and Y(−Z) are negatively correlated, so this beats two independent paths. Pitfall: the standard error must be computed from the N/2 pair averages (the independent samples), not from the N correlated payoffs.

**Control variates.** Use X = e^{−rT}S_T, whose expectation is known exactly (E[X] = S₀ under Q):
$$Y_{cv} = Y - b\,(X - S_0), \qquad b^* = \frac{\text{Cov}(Y, X)}{\text{Var}(X)}, \qquad \text{Var}(Y_{cv}) = (1 - \rho^2)\,\text{Var}(Y)$$
b* is the slope of a regression of Y on X, estimated from the same paths (bias O(1/N), negligible). The gain depends on ρ = Corr(Y, X): huge deep in the money (the call is almost S_T − K, linear in the control), small out of the money (most payoffs are zero). Combined with antithetics the two complement each other: antithetics cancel the odd part of the payoff in Z, the control removes the linear part.

### 4.3 Finite differences

**Grid.** Prices S_j = jΔS, j = 0..M, up to S_max = max(S, K)·e^{4σ√T} (4 standard deviations of ln S_T: far enough that the boundary values below are accurate). ΔS is chosen so the spot is exactly a node (no interpolation). Time runs backwards in τ = T − t, from the payoff at τ = 0 to today, in N steps of Δτ = T/N.

**Discretisation.** In τ the PDE is V_τ = ½σ²S²V_SS + rSV_S − rV. Central differences at node j give, with S_j = jΔS,
$$(LV)_j = a_j V_{j-1} + b_j V_j + c_j V_{j+1}, \quad a_j = \tfrac12\Delta\tau(\sigma^2j^2 - rj),\; b_j = -\Delta\tau(\sigma^2j^2 + r),\; c_j = \tfrac12\Delta\tau(\sigma^2j^2 + rj)$$
and one time step of the θ-scheme is
$$(I - \theta L)\,V^{n+1} = (I + (1 - \theta)L)\,V^n$$

| Scheme | θ | Cost per step | Stability | Order (time, space) |
|---|---|---|---|---|
| Explicit | 0 | O(M), no solve | only if Δτ ≤ 1/(σ²M² + r) | (1, 2) |
| Implicit | 1 | tridiagonal solve, O(M) | unconditional | (1, 2) |
| Crank-Nicolson | ½ | tridiagonal solve, O(M) | unconditional | (2, 2) |

- **Explicit stability:** the condition comes from the top node j = M (largest diffusion coefficient). Doubling M forces 4x more time steps. Below the threshold, errors are amplified at every step and the solution explodes (the test sees about −5·10³⁹ with half the required steps).
- **Thomas algorithm:** Gaussian elimination specialised to tridiagonal matrices, O(M) per step instead of O(M³).
- **Rannacher smoothing:** pure Crank-Nicolson is only marginally damped for high-frequency modes, and the payoff's kink at K excites them, producing oscillations (mostly in gamma). The first two steps are implicit, which damps them without losing second order overall.

**Boundary conditions.** Call: V = 0 at S = 0, V = S_max − Ke^{−rτ} at S_max. Put: V = Ke^{−rτ} at S = 0 (exactly K for an American put, which is exercised there), V = 0 at S_max.

**American exercise.** After each step, V_j = max(V_j, payoff_j): wherever exercising is worth more than continuing, the holder exercises. This projection is simple and robust but only first-order accurate in time near the early-exercise boundary; PSOR (projected SOR) solves the linear complementarity problem exactly at each step. The boundary itself is where V first equals the payoff (S ≈ 69 for K = 100, r = 5%, σ = 30%, T = 1).

**Greeks from the grid.** Delta and gamma are central differences around the spot node, so they come for free with the price, including for American options, which have no closed form.

---

## 5. Design decisions

- **Project layout:** public headers in `include/optpricer/` so users write `#include <optpricer/...>` (no name clashes, clear origin, separates the public interface from `src/`); implementation in `src/`; a thin demo in `apps/`; tests in `tests/`; bindings, examples and benchmarks in `python/`.
- **Library vs executable:** all pricing code is in a static library (`optpricer`). The demo app, the tests and the Python module all link the same library; you cannot link against an executable, and each consumer has its own `main()`. STATIC because the library is small and has few consumers; it is compiled as position-independent code so it can be linked into the Python module (see Binding approach).
- **Build:** target-based CMake only. Include directory is PUBLIC (the library and its users both need it); links are PRIVATE; warning flags (`-Wall -Wextra -Wpedantic`, `/W4` on MSVC) are PRIVATE so they never apply to third-party code like Catch2. `CMAKE_CXX_EXTENSIONS OFF` for strict C++17. `compile_commands.json` exported for the editor.
- **Invalid input handling:** `validate_inputs` throws `std::invalid_argument` if S ≤ 0, K ≤ 0, σ ≤ 0 or T ≤ 0. Chosen over returning NaN because bad inputs are a bug in the caller and should fail loudly at the source, not propagate silently through a risk report. It is called from `d1`, which every pricing function goes through, so all of them are covered from one place. **r is not validated:** negative rates are real (EUR and JPY rates were below zero for years) and the formulas handle them. **Possible improvement:** at T = 0 the value is well defined (the payoff), so the pricer could return intrinsic value instead of throwing.
- **Units and conventions:** `double` everywhere (prices are not integers, and integer division silently breaks ln(S/K)); r continuously compounded and annualized; σ annualized; T in years; Greeks in mathematical units (see §3).
- **Internal helpers:** `d1` and `d2` live in an anonymous namespace in `black_scholes.cpp`, so they are private to that file and not part of the public API. `d2` calls `d1` so the formula exists in one place.
- **Testing strategy and tolerances:** Catch2 v3, pulled with CMake FetchContent and pinned to a release tag for reproducible builds. Tolerances are chosen per test, never `==` on doubles:
  - Reference values (Hull) are printed rounded, so the tolerance is half the last printed digit (e.g. 4.76 → ±0.005).
  - Exact identities (put-call parity, Δ_call − Δ_put = 1, vega = ΓS²σT, the PDE) only suffer rounding error: 1e-10 absolute or 1e-12 relative.
  - Finite-difference checks: the step h is a trade-off. Too large and the O(h²) truncation error dominates (this broke the gamma and vega checks for short-dated, low-vol options at first); too small and rounding error, which grows like ε/h (or ε/h² for a second difference), dominates. I use h relative to S (1e-4·S for first differences, 1e-3·S for the second difference), h = 1e-5 for σ, r and T.
  - Bounds are closed intervals: deep ITM, delta rounds to exactly 1.0 in double, so a strict Δ < 1 check fails for the wrong reason.
- **Binding approach:** pybind11 for the C++/Python glue and scikit-build-core as the build backend, so `pip install .` runs CMake and produces a normal wheel. Alternatives: ctypes or cffi (no C++ support, manual type conversion), Cython (a third language to maintain), nanobind (lighter and faster to compile, but pybind11 is the most widely used and documented).
  - **`py::vectorize`:** every scalar C++ function is wrapped so it also accepts NumPy arrays with broadcasting, and the loop over elements runs in C++. One C++ function serves both scalar and array use, with no Python loop.
  - **Position-independent code:** the Python module is a shared library, so the static `optpricer` library linked into it must be compiled with `POSITION_INDEPENDENT_CODE ON`.
  - **Module layout:** the compiled module is `optpricer._core`; the package `optpricer/__init__.py` re-exports it. This leaves room for pure-Python helpers later without touching the C++.
  - **Errors:** pybind11 translates `std::invalid_argument` into `ValueError` automatically, so the input-validation decision carries over to Python for free.
  - **Build switches:** when pip builds the package (`SKBUILD` is set), CMake skips Catch2 and the demo app; the C++ tests are built only for normal CMake builds.
  - **Enums and result structs** (`OptionType`, `VarianceReduction`, `ExerciseStyle`, `FdScheme`, `McResult`, `FdResult`) are exposed with `py::enum_` and read-only `py::class_`. `None` is a reserved word in Python, so `VarianceReduction::None` is exposed as `VarianceReduction.Plain`.
  - **GIL:** the Monte Carlo and finite-difference bindings release Python's global interpreter lock (`py::gil_scoped_release`) while computing, so other Python threads can run in parallel.
- **Monte Carlo API:** one function, `mc_european_price`, with the method chosen by an `enum class VarianceReduction` parameter that defaults to `None` (default arguments go in the header only, so existing callers did not change). It returns a struct with the price and its standard error, because an MC price without an error bar cannot be interpreted. `n_paths` always means the number of payoff evaluations, so methods are compared at equal cost. `OptionType` lives in its own header because both Monte Carlo and finite differences use it.
- **Finite-difference API:** one θ-scheme implementation serves explicit, implicit and Crank-Nicolson; the result struct includes the grid delta and gamma. `fd_explicit_min_time_steps` exposes the stability condition so callers (and tests) can choose a stable explicit grid.
- **Continuous integration (GitHub Actions):** on every push and pull request,
  - C++ build and Catch2 tests on Linux (GCC), macOS (Apple Clang) and Windows (MSVC), since each compiler catches different non-portable code (example: a test file used `std::max` without `#include <algorithm>`; it compiled on GCC and Clang only because another header included it indirectly, and could have failed on MSVC);
  - the same tests in Debug under AddressSanitizer and UndefinedBehaviorSanitizer (out-of-bounds, use-after-free, signed overflow), clean today;
  - the Python package installed with pip and tested with pytest on Python 3.10 and 3.13, on Linux and macOS.
  Monte Carlo tests use fixed seeds and 4-standard-error bands, so CI is deterministic on each platform.
- **Benchmark methodology:** same algorithm and same numbers in each implementation (checked before timing), best of several runs (`time.perf_counter`), Release build (scikit-build-core's default). Benchmarks are not run in CI: shared CI machines give noisy timings.

---

## 6. Results

Black-Scholes engine vs Hull's worked examples (all tests pass):

| Quantity | Inputs | Hull | Mine |
|---|---|---|---|
| Call price | S=42, K=40, r=10%, σ=20%, T=0.5 | 4.76 | 4.7594 |
| Put price | same | 0.81 | 0.8086 |
| Call delta | S=49, K=50, r=5%, σ=20%, T=20 weeks | 0.522 | 0.5216 |
| Gamma | same | 0.066 | 0.0655 |
| Vega | same | 12.1 | 12.105 |
| Call theta (per year) | same | −4.31 | −4.3054 |
| Call rho | same | 8.91 | 8.9066 |

Put-call parity on the first example: C − P = 3.95082 and S − Ke^{−rT} = 3.95082.

C++ test suite: 55 tests (Black-Scholes reference values, parity, no-arbitrage bounds, monotonicity, finite-difference checks on all five Greeks, PDE consistency, normal-distribution tails, invalid inputs; Monte Carlo convergence and variance reduction; finite-difference convergence order, stability and American-option properties). Clean under AddressSanitizer and UBSan.

Python bindings (79 pytest tests):
- **vs SciPy:** all ten functions (prices and Greeks) on 2,000 random inputs (S, K in [50, 150], r in [−1%, 8%], σ in [5%, 80%], T in [0.05, 5] years) agree to a relative tolerance of 1e-10. `norm_cdf` matches SciPy down to x = −10 (N(−10) ≈ 7.6e-24) with relative tolerance 1e-12.
- **vs QuantLib** (`AnalyticEuropeanEngine`, flat continuous rate, Actual/365 Fixed): price, delta, gamma, vega, rho and theta for calls and puts, on six cases including a negative rate and a 5-year maturity, agree within **1e-8**. QuantLib uses the same units: vega and rho per 1.00, theta per year.
- **Vectorization:** a 1,000-strike grid in one call gives exactly the same numbers as a Python loop; a strike × maturity surface works through NumPy broadcasting.

**Monte Carlo** (`docs/mc_convergence.png`): all four methods converge at the 1/√N rate, and the reported standard errors match the actual RMS errors against the closed form over 20 seeds. Variance-reduction factor (SE_plain / SE_method)² at equal cost, 100,000 paths, calls (seed 42; exact values vary slightly by platform):

| Case | Antithetic | Control variate | Both |
|---|---|---|---|
| OTM (S=80, K=100, r=5%, σ=20%, T=1) | 1.1x | 2.0x | 30x |
| ATM (S=K=100) | 2.0x | 7.0x | 29x |
| ITM (S=120, K=100) | 6.8x | 40x | 520x |
| Hull (S=42, K=40, r=10%, T=0.5) | 4.2x | 13x | 153x |

Accounting for cost (antithetic paths reuse one normal draw, so they are cheaper), the combined method is about 40x more efficient than plain MC at the money.

**Finite differences** (`docs/fd_convergence.png`): ATM European call (σ=20%, T=1), error vs Black-Scholes:

| M = N | 100 | 200 | 400 | 800 |
|---|---|---|---|---|
| Crank-Nicolson | 1.2e-2 | 3.1e-3 | 7.7e-4 | 1.9e-4 |
| Implicit | 2.3e-2 | 8.3e-3 | 3.4e-3 | 1.5e-3 |

Crank-Nicolson divides the error by 4 each time the grid doubles (second order). Explicit reaches similar accuracy only with N = 401, 1,601, 6,401 and 25,601 time steps, the minimum for stability.

American put, optpricer (Crank-Nicolson, 800 x 800) vs QuantLib (`FdBlackScholesVanillaEngine`, 2000 x 2000):

| S | K | r | σ | T | European (BS) | optpricer American | QuantLib American | Difference |
|---|---|---|---|---|---|---|---|---|
| 50 | 50 | 10% | 40% | 5 months | 4.0752 | 4.2828 | 4.2831 | −3.8e−4 |
| 100 | 100 | 5% | 20% | 1 year | 5.5735 | 6.0893 | 6.0901 | −7.3e−4 |
| 90 | 100 | 5% | 30% | 1 year | 13.7840 | 14.7049 | 14.7059 | −9.6e−4 |
| 110 | 100 | 3% | 25% | 2 years | 7.7557 | 8.1493 | 8.1500 | −7.2e−4 |
| 40 | 50 | 6% | 20% | 6 months | 8.7705 | 10.0000 | 10.0000 | 0 |

The first row is Hull's American put example: early-exercise premium ≈ 0.21. The remaining gap (< 1e-3) comes from the projection method. American call = European call on the same grid (no early exercise without dividends, Merton).

**Benchmarks** (`docs/benchmark.png`, Linux x86-64, Python 3.13, NumPy 2.5; rerun `python/benchmarks/benchmark.py` on your machine):

| Workload | optpricer (C++) | Alternative | C++ speed-up |
|---|---|---|---|
| Black-Scholes, 100,000 options | 4.9 ms | pure-Python loop: 81 ms | 17x |
| Black-Scholes, 1,000,000 options | 59 ms | NumPy + SciPy: 40 ms | 0.7x |
| Monte Carlo, 1,000,000 paths | 29 ms | NumPy: 15 ms | 0.5x |
| Finite differences, 200 x 200 | 0.36 ms | NumPy + SciPy: 6.0 ms | 16x |
| Finite differences, 800 x 800 | 5.8 ms | NumPy + SciPy: 37 ms | 6x |

Interpretation:
- **Fully vectorizable work (closed form on arrays, one-step MC):** NumPy already runs compiled loops, and its `log`/`exp` are SIMD-vectorized while `std::log`/`std::exp` are called one value at a time. `py::vectorize` adds per-element overhead and my d₁ is recomputed inside d₂; a tight hand-written loop measured about equal to NumPy, not faster. NumPy's normal generator (ziggurat) is also faster than `std::normal_distribution`. C++'s advantage here would come from threads, not from the language.
- **Sequential work (FD time stepping):** each step depends on the previous one, so NumPy pays Python's per-step overhead (array allocation, function calls). C++ wins by 4x to 27x, most on small grids where the overhead dominates.
- Against plain Python loops, C++ is 13x to 20x faster.

---

## 7. Interview Q&A

**Why doesn't the expected return μ appear in the Black-Scholes price?**
Because the option can be replicated by a delta-hedged portfolio of stock and cash. Hedging removes the risk, and a riskless portfolio must earn r, so μ cancels out of the PDE. The price depends only on what can be hedged, not on anyone's view of the stock's return.

**Why must the hedged portfolio earn exactly r?**
It is riskless. If it earned more than r, borrow at r and buy it; if less, short it and invest at r. Both are arbitrages.

**What is N(d₂)? What is N(d₁)?**
N(d₂) is the risk-neutral probability that the call ends in the money. N(d₁) is the call's delta, the number of shares in the hedge.

**What is the difference between the real-world measure P and the risk-neutral measure Q?**
Under P the stock drifts at μ (what actually happens). Under Q it drifts at r; Q is a pricing device under which discounted prices are martingales. Prices are expectations under Q, not P.

**Why is there a −½σ² in the drift of ln S?**
Itô's lemma: the second-order term survives because (dW)² = dt. Intuitively it is the Jensen/convexity correction between the mean and the median of a lognormal.

**What is gamma and why does a trader care?**
The rate of change of delta. High gamma means the hedge goes stale quickly and must be rebalanced often. Long gamma positions pay theta (time decay) in exchange.

**How did you validate your Greeks?**
Against Hull's printed values, against finite-difference "bump and reprice" estimates from my own price function, against identities from put-call parity, and by checking that price, delta, gamma and theta satisfy the Black-Scholes PDE.

**Why compute N(x) with erfc?**
1 + erf(x) loses almost all its precision for large negative x (catastrophic cancellation). erfc computes the tail directly. Same reason the put Greeks use N(−x) rather than 1 − N(x).

**What does "undefined reference/undefined symbol" mean?**
A linker error: a function was declared (so the call compiled) but its definition was never linked in, usually because its .cpp file is not part of the target.

**How did you expose a C++ library to Python, and why is it fast with NumPy arrays?**
pybind11 bindings built with scikit-build-core. Each function is wrapped with `py::vectorize`, so an array of strikes crosses the C++/Python boundary once and the loop runs in compiled code, instead of calling into C++ once per element from a Python loop.

**What is position-independent code and why did you need it?**
Machine code that works wherever it is loaded in memory. A shared library (like a Python extension module) can be loaded at any address, so all code inside it, including the static library linked into it, must be compiled as PIC.

**How do you know your pricer is right?**
Three independent references: Hull's textbook values, an independent SciPy implementation (1e-10), and QuantLib (1e-8), on top of mathematical identities (parity, the PDE) and finite-difference checks of every Greek.

**What is the convergence rate of Monte Carlo, and how do you speed it up?**
The error decreases like 1/√N regardless of dimension. You cannot change the rate with plain sampling, only the constant: variance reduction (antithetic variates, control variates, importance sampling). My combined antithetic + control-variate estimator gives 30x to 500x less variance at equal cost on European calls. (Quasi-Monte Carlo with low-discrepancy sequences can improve the rate itself towards ~1/N for smooth problems.)

**How do you compute the standard error with antithetic variates?**
From the pair averages: they are the independent samples. Treating the 2N payoffs as independent understates the error, because each pair is correlated by construction.

**Why does a control variate work, and what makes a good one?**
Y − b(X − E[X]) has the same mean as Y for any b, and with b = Cov(Y,X)/Var(X) its variance is (1 − ρ²)Var(Y). A good control is cheap, has a known expectation and is highly correlated with the payoff: the discounted terminal price for vanilla options, or a geometric Asian option (closed form) for an arithmetic Asian.

**Explicit vs implicit vs Crank-Nicolson?**
Explicit is cheap per step but only stable if Δt ≤ 1/(σ²M² + r), so refining the price grid forces quadratically more time steps. Implicit and Crank-Nicolson solve a tridiagonal system per step (Thomas algorithm, O(M)) and are unconditionally stable; Crank-Nicolson is second order in time, implicit first. Crank-Nicolson can oscillate near the payoff kink, hence a few implicit (Rannacher) steps at the start.

**How do you price an American option on a grid?**
Step backwards in time as for a European option, but after each step replace the value by max(continuation value, exercise value). The early-exercise boundary is where the two meet. More accurate: PSOR, which solves the resulting linear complementarity problem at each step.

**Should you ever exercise an American call early?**
Not on a non-dividend-paying stock: the call is worth at least S − Ke^{−rT} > S − K, so selling it beats exercising (Merton). With dividends, early exercise just before an ex-dividend date can be optimal. For puts, early exercise is optimal when deep enough in the money: receiving K now and earning interest beats waiting.

**Is C++ always faster than NumPy?**
No. For fully vectorizable work NumPy is already compiled, SIMD-optimized C, and my benchmark shows it slightly faster than my C++ for the closed form and one-step Monte Carlo. C++ wins clearly for sequential algorithms (6x to 27x on finite-difference time stepping) and against Python loops (13x to 20x). Measuring before claiming is the point.

**What does your CI check?**
Build and tests on GCC, Clang and MSVC; the same tests under AddressSanitizer and UBSan; the Python package on two Python versions and two OSes. Every push.

**PUBLIC vs PRIVATE in `target_include_directories`?**
PRIVATE: only used when compiling this target. PUBLIC: used for this target and passed on to every target that links it. INTERFACE: only for consumers.

---

## 8. Log

- **2026-12-02:** Installed the toolchain (Clang, CMake, VS Code). First build. Found and removed an accidental Git repository in my home folder.
- **2026-12-03:** Phase 0 done: library + executable targets, warnings, Debug/Release builds, `compile_commands.json`, README, LICENSE, NOTES skeleton. Signed off with a 7/7 quiz.
- **2026-12-05:** Itô's lemma, d(ln S) and the exact GBM solution.
- **2026-12-12:** Derived the Black-Scholes PDE by delta hedging, then the closed-form call and put (risk-neutral expectation, completing the square) and put-call parity. Derived delta and gamma.
- **2026-12-13:** Coded N(x) and φ(x), the call and put prices (matched Hull: 4.76 / 0.81), delta, gamma and vega. Set up Catch2. Learned the finite-difference step-size trade-off when the first versions of two tests failed.
- **2026-12-14:** Derived and coded rho and theta. Build failures traced to iCloud syncing the Desktop; moved the repo to `~/dev`. 27/27 tests.
- **2026-12-15:** Input validation (`std::invalid_argument`), 28/28 tests. **Phase 2 complete.**
- **2026-12-18:** Python bindings with pybind11 + scikit-build-core; every function NumPy-vectorized with `py::vectorize`. 59 pytest tests: matches SciPy (1e-10) and QuantLib (1e-8). **Phase 3 complete.**
- **2026-12-19:** Monte Carlo pricer: exact GBM sampling, standard errors, antithetic and control variates (up to ~500x variance reduction at equal cost). Python bindings for MC; convergence plot shows the 1/√N rate. **Phase 4 complete.**
- **2026-12-20:** Finite-difference PDE solver (explicit, implicit, Crank-Nicolson with Rannacher start, Thomas algorithm), American options by projection; Crank-Nicolson converges at second order; American put matches QuantLib to 1e-3. **Phase 5 complete.** GitHub Actions CI (3 OSes, sanitizers, Python), benchmarks vs NumPy (C++ wins on sequential FD, NumPy matches or beats it on fully vectorized work). **Phase 6 complete.**
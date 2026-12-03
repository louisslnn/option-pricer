# C++ Option Pricer — Notes

My interview-prep notebook. Every derivation, design decision and key result goes here, written in my own words.

---

## 1. Model assumptions
<!-- The Black-Scholes world: what is assumed about the underlying, rates, volatility, markets. Which assumptions break in practice, and how desks deal with it. -->

## 2. Black-Scholes derivation
<!-- From GBM and Itô's lemma to the PDE via a delta-hedged portfolio. Then the closed-form call and put prices. Risk-neutral pricing intuition. -->

### 2.1 Itô's lemma
### 2.2 Delta-hedging argument and the PDE
### 2.3 Closed-form solution
### 2.4 Put-call parity

## 3. Greeks
<!-- Derive each one by hand for calls and puts. Intuition: what it measures, its sign, how a trader uses it. -->

| Greek | Formula (call) | Formula (put) | Intuition |
|-------|----------------|---------------|-----------|
| Delta | | | |
| Gamma | | | |
| Vega  | | | |
| Theta | | | |
| Rho   | | | |

## 4. Numerical methods

### 4.1 Normal CDF implementation
<!-- How N(x) is computed and why erfc is used in the tails. -->

### 4.2 Monte Carlo
<!-- Estimator, confidence interval, 1/√N convergence, RNG choice, antithetic and control variates and why they reduce variance. -->

### 4.3 Finite differences
<!-- Grid, boundary conditions, explicit-scheme stability condition, Crank-Nicolson, American early exercise. -->

## 5. Design decisions
<!-- One entry per decision: what I chose, the alternatives, and why. -->

- **Project layout:**
- **Library vs executable:**
- **Invalid input handling:**
- **Units and conventions:**
- **Testing strategy and tolerances:**
- **Binding approach:**

## 6. Results
<!-- Validation against QuantLib, convergence plots, variance-reduction gains, benchmarks. Link to the figures. -->

## 7. Interview Q&A
<!-- Questions I've been asked or quizzed on, with my best answer. -->

## 8. Log
<!-- Dated one-liners: what I finished, what broke, what I learned. -->
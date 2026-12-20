"""Finite-difference study for the Phase 5 checkpoint.

Produces:
  1. docs/fd_convergence.png
     left:  pricing error vs grid size (log-log) for the explicit, implicit and
            Crank-Nicolson schemes on a European call, with slope references;
     right: American vs European put value against the spot price, with the payoff,
            showing the early-exercise premium and where exercising becomes optimal.
  2. A Markdown table comparing the American put with QuantLib (if installed),
     printed to the terminal for NOTES.md.

Run from the repo root after `pip install .`:
    pip install matplotlib QuantLib
    python python/examples/fd_convergence.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter, ScalarFormatter
import numpy as np

import optpricer as op

EU, AM = op.ExerciseStyle.European, op.ExerciseStyle.American
CALL, PUT = op.OptionType.Call, op.OptionType.Put


def convergence_panel(ax) -> None:
    S, K, r, sigma, T = 100.0, 100.0, 0.05, 0.20, 1.0
    exact = float(op.bs_call_price(S, K, r, sigma, T))
    sizes = np.array([25, 50, 100, 200, 400, 800])

    schemes = {
        "Crank-Nicolson (N = M)": lambda m: op.fd_price(S, K, r, sigma, T, CALL, EU, op.FdScheme.CrankNicolson, m, m),
        "Implicit (N = M)": lambda m: op.fd_price(S, K, r, sigma, T, CALL, EU, op.FdScheme.Implicit, m, m),
        "Explicit (N = stability minimum)": lambda m: op.fd_price(
            S, K, r, sigma, T, CALL, EU, op.FdScheme.Explicit, m,
            op.fd_explicit_min_time_steps(S, K, r, sigma, T, m)),
    }
    for label, run in schemes.items():
        errors = [abs(run(int(m)).price - exact) for m in sizes]
        ax.loglog(sizes, errors, "o-", label=label)

    # Slope references anchored at the coarsest grid.
    first = abs(schemes["Crank-Nicolson (N = M)"](int(sizes[0])).price - exact)
    ax.loglog(sizes, first * (sizes[0] / sizes) ** 2, "k:", label="slope -2 (second order)")
    ax.loglog(sizes, first * (sizes[0] / sizes), "k--", alpha=0.5, label="slope -1 (first order)")

    ax.set_xticks(sizes)
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Price-grid intervals M")
    ax.set_ylabel("|FD price - Black-Scholes|")
    ax.set_title("European call (S=K=100, r=5%, σ=20%, T=1)", fontsize=9)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7)


def american_panel(ax) -> None:
    K, r, sigma, T = 100.0, 0.05, 0.30, 1.0
    spots = np.linspace(50.0, 150.0, 101)
    am = [op.fd_price(s, K, r, sigma, T, PUT, AM).price for s in spots]
    eu = [op.fd_price(s, K, r, sigma, T, PUT, EU).price for s in spots]
    payoff = np.maximum(K - spots, 0.0)

    ax.plot(spots, am, label="American put")
    ax.plot(spots, eu, label="European put")
    ax.plot(spots, payoff, "k--", alpha=0.6, label="Payoff max(K - S, 0)")

    # Early-exercise boundary today: the largest spot where the American value equals the payoff.
    exercised = [s for s, v, p in zip(spots, am, payoff) if p > 0 and abs(v - p) < 1e-9]
    if exercised:
        boundary = max(exercised)
        ax.axvline(boundary, color="grey", alpha=0.4)
        ax.annotate(f"exercise now if S ≤ {boundary:.0f}", (boundary, 35), fontsize=8,
                    xytext=(5, 0), textcoords="offset points")

    ax.set_xlabel("Spot S")
    ax.set_ylabel("Option value")
    ax.set_title("American vs European put (K=100, r=5%, σ=30%, T=1)", fontsize=9)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7)


def quantlib_table() -> str:
    try:
        import QuantLib as ql
    except ImportError:
        return "(QuantLib not installed: skipping the comparison table)"

    today = ql.Date(15, ql.January, 2026)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()

    def ql_american_put(S, K, r, sigma, days):
        process = ql.BlackScholesMertonProcess(
            ql.QuoteHandle(ql.SimpleQuote(S)),
            ql.YieldTermStructureHandle(ql.FlatForward(today, 0.0, dc, ql.Continuous)),
            ql.YieldTermStructureHandle(ql.FlatForward(today, r, dc, ql.Continuous)),
            ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today, ql.NullCalendar(), sigma, dc)),
        )
        option = ql.VanillaOption(ql.PlainVanillaPayoff(ql.Option.Put, K), ql.AmericanExercise(today, today + days))
        option.setPricingEngine(ql.FdBlackScholesVanillaEngine(process, 2000, 2000))
        return option.NPV()

    cases = [(50.0, 50.0, 0.10, 0.40, 152), (100.0, 100.0, 0.05, 0.20, 365),
             (90.0, 100.0, 0.05, 0.30, 365), (110.0, 100.0, 0.03, 0.25, 730), (40.0, 50.0, 0.06, 0.20, 182)]
    lines = ["American put: optpricer (Crank-Nicolson, 800 x 800) vs QuantLib (FD engine, 2000 x 2000):", "",
             "| S | K | r | σ | T (days) | European (BS) | optpricer American | QuantLib American | Difference |",
             "|---|---|---|---|---|---|---|---|---|"]
    for S, K, r, sigma, days in cases:
        T = days / 365.0
        mine = op.fd_price(S, K, r, sigma, T, PUT, AM, op.FdScheme.CrankNicolson, 800, 800).price
        ref = ql_american_put(S, K, r, sigma, days)
        euro = float(op.bs_put_price(S, K, r, sigma, T))
        lines.append(f"| {S:g} | {K:g} | {r:.0%} | {sigma:.0%} | {days} | {euro:.4f} | {mine:.4f} | {ref:.4f} | {mine - ref:+.1e} |")
    return "\n".join(lines)


if __name__ == "__main__":
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.8))
    convergence_panel(left)
    american_panel(right)
    fig.tight_layout()
    out = Path("docs/fd_convergence.png")
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150)
    print(f"Saved {out}\n")
    print(quantlib_table())
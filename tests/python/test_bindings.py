"""Tests for the optpricer Python bindings.

Run from the repo root after `pip install .`:
    pip install pytest scipy QuantLib
    pytest tests/python -v

The SciPy and QuantLib tests are skipped automatically if those packages are missing.
"""
import math

import numpy as np
import pytest

import optpricer

PRICE_AND_GREEKS = [
    "bs_call_price", "bs_put_price",
    "bs_call_delta", "bs_put_delta", "bs_gamma", "bs_vega",
    "bs_call_rho", "bs_put_rho", "bs_call_theta", "bs_put_theta",
]


# ---------------------------------------------------------------------------
# The module loads and exposes the full API
# ---------------------------------------------------------------------------

def test_version_is_a_string():
    assert isinstance(optpricer.__version__, str) and optpricer.__version__


@pytest.mark.parametrize("name", PRICE_AND_GREEKS + ["norm_cdf", "norm_pdf"])
def test_function_is_exposed(name):
    assert callable(getattr(optpricer, name))


# ---------------------------------------------------------------------------
# Same numbers as the C++ tests: the bindings must not change any result
# ---------------------------------------------------------------------------

def test_hull_prices():
    # Hull's worked example (BSM chapter): call ~ 4.76, put ~ 0.81 (printed to 2 decimals).
    assert optpricer.bs_call_price(42.0, 40.0, 0.10, 0.20, 0.5) == pytest.approx(4.76, abs=0.005)
    assert optpricer.bs_put_price(42.0, 40.0, 0.10, 0.20, 0.5) == pytest.approx(0.81, abs=0.005)


def test_keyword_arguments():
    by_position = optpricer.bs_call_price(42.0, 40.0, 0.10, 0.20, 0.5)
    by_keyword = optpricer.bs_call_price(T=0.5, sigma=0.20, r=0.10, K=40.0, S=42.0)
    assert by_keyword == by_position


def test_scalar_in_scalar_out():
    price = optpricer.bs_call_price(42.0, 40.0, 0.10, 0.20, 0.5)
    assert np.ndim(price) == 0
    assert math.isfinite(float(price))


def test_integers_are_accepted():
    # Python ints are converted to double, so 42 and 42.0 give the same price.
    assert optpricer.bs_call_price(42, 40, 0.10, 0.20, 0.5) == optpricer.bs_call_price(42.0, 40.0, 0.10, 0.20, 0.5)


# ---------------------------------------------------------------------------
# Vectorization: py::vectorize turns every function into a NumPy ufunc-like call
# ---------------------------------------------------------------------------

def test_strike_grid_in_one_call():
    # Phase 3 checkpoint: price a 1,000-strike grid in a single call.
    strikes = np.linspace(50.0, 150.0, 1000)
    prices = optpricer.bs_call_price(100.0, strikes, 0.05, 0.2, 1.0)

    assert prices.shape == (1000,)
    # Same result as looping over scalars in Python.
    looped = np.array([optpricer.bs_call_price(100.0, k, 0.05, 0.2, 1.0) for k in strikes])
    np.testing.assert_array_equal(prices, looped)
    # A call is worth less when the strike is higher.
    assert np.all(np.diff(prices) < 0)


def test_broadcasting_strike_by_maturity_surface():
    # A (5, 1) column of maturities against a (1, 7) row of strikes gives a (5, 7) price surface.
    T = np.array([0.25, 0.5, 1.0, 2.0, 5.0])[:, None]
    K = np.linspace(80.0, 120.0, 7)[None, :]
    surface = optpricer.bs_call_price(100.0, K, 0.03, 0.25, T)
    assert surface.shape == (5, 7)
    assert surface[2, 3] == pytest.approx(optpricer.bs_call_price(100.0, K[0, 3], 0.03, 0.25, T[2, 0]), abs=1e-14)


@pytest.mark.parametrize("name", PRICE_AND_GREEKS)
def test_every_function_vectorizes(name):
    f = getattr(optpricer, name)
    spots = np.array([80.0, 100.0, 120.0])
    out = f(spots, 100.0, 0.05, 0.2, 1.0)
    assert out.shape == (3,)
    for i, s in enumerate(spots):
        assert out[i] == f(s, 100.0, 0.05, 0.2, 1.0)


# ---------------------------------------------------------------------------
# Errors: std::invalid_argument in C++ arrives in Python as ValueError
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("S, K, sigma, T", [
    (100.0, 100.0, -0.2, 1.0),   # sigma < 0
    (100.0, 100.0, 0.0, 1.0),    # sigma = 0
    (100.0, 100.0, 0.2, 0.0),    # T = 0
    (-5.0, 100.0, 0.2, 1.0),     # S < 0
    (100.0, 0.0, 0.2, 1.0),      # K = 0
])
def test_invalid_inputs_raise_value_error(S, K, sigma, T):
    with pytest.raises(ValueError):
        optpricer.bs_call_price(S, K, 0.05, sigma, T)


def test_invalid_value_inside_an_array_raises():
    with pytest.raises(ValueError):
        optpricer.bs_call_price(100.0, np.array([90.0, -1.0, 110.0]), 0.05, 0.2, 1.0)


def test_negative_rates_are_allowed():
    # Negative rates exist (EUR, JPY), so r is deliberately not validated.
    assert optpricer.bs_call_price(100.0, 100.0, -0.01, 0.2, 1.0) > 0.0


# ---------------------------------------------------------------------------
# Independent reference 1: a 10-line SciPy implementation of Black-Scholes
# ---------------------------------------------------------------------------

def _scipy_bs(S, K, r, sigma, T):
    norm = pytest.importorskip("scipy.stats").norm
    sqrtT = np.sqrt(T)
    d1 = (np.log(S / K) + (r + 0.5 * sigma**2) * T) / (sigma * sqrtT)
    d2 = d1 - sigma * sqrtT
    disc = np.exp(-r * T)
    return {
        "bs_call_price": S * norm.cdf(d1) - K * disc * norm.cdf(d2),
        "bs_put_price": K * disc * norm.cdf(-d2) - S * norm.cdf(-d1),
        "bs_call_delta": norm.cdf(d1),
        "bs_put_delta": -norm.cdf(-d1),
        "bs_gamma": norm.pdf(d1) / (S * sigma * sqrtT),
        "bs_vega": S * norm.pdf(d1) * sqrtT,
        "bs_call_rho": K * T * disc * norm.cdf(d2),
        "bs_put_rho": -K * T * disc * norm.cdf(-d2),
        "bs_call_theta": -S * norm.pdf(d1) * sigma / (2 * sqrtT) - r * K * disc * norm.cdf(d2),
        "bs_put_theta": -S * norm.pdf(d1) * sigma / (2 * sqrtT) + r * K * disc * norm.cdf(-d2),
    }


@pytest.mark.parametrize("name", PRICE_AND_GREEKS)
def test_matches_scipy(name):
    rng = np.random.default_rng(0)
    n = 2000
    S = rng.uniform(50, 150, n)
    K = rng.uniform(50, 150, n)
    r = rng.uniform(-0.01, 0.08, n)
    sigma = rng.uniform(0.05, 0.8, n)
    T = rng.uniform(0.05, 5.0, n)
    expected = _scipy_bs(S, K, r, sigma, T)[name]
    got = getattr(optpricer, name)(S, K, r, sigma, T)
    # Same formulas evaluated two ways: only floating-point rounding differs.
    np.testing.assert_allclose(got, expected, rtol=1e-10, atol=1e-12)


def test_norm_functions_match_scipy():
    norm = pytest.importorskip("scipy.stats").norm
    x = np.linspace(-10, 10, 401)
    np.testing.assert_allclose(optpricer.norm_pdf(x), norm.pdf(x), rtol=1e-13, atol=0)
    # Relative tolerance even in the far tail (N(-10) ~ 7.6e-24): this is what erfc buys.
    np.testing.assert_allclose(optpricer.norm_cdf(x), norm.cdf(x), rtol=1e-12, atol=0)


# ---------------------------------------------------------------------------
# Independent reference 2: QuantLib, the industry-standard open-source library
# ---------------------------------------------------------------------------
# Setup: flat continuously-compounded rate, flat volatility, no dividends,
# Actual/365 Fixed day count, so T = days / 365 exactly. QuantLib's AnalyticEuropeanEngine
# returns vega and rho per 1.00 and theta per year, the same conventions as optpricer.

def _quantlib_greeks(option_type, S, K, r, sigma, days):
    ql = pytest.importorskip("QuantLib")
    today = ql.Date(15, ql.January, 2026)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()

    spot = ql.QuoteHandle(ql.SimpleQuote(S))
    rate = ql.YieldTermStructureHandle(ql.FlatForward(today, r, dc, ql.Continuous))
    div = ql.YieldTermStructureHandle(ql.FlatForward(today, 0.0, dc, ql.Continuous))
    vol = ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today, ql.NullCalendar(), sigma, dc))
    process = ql.BlackScholesMertonProcess(spot, div, rate, vol)

    ql_type = ql.Option.Call if option_type == "call" else ql.Option.Put
    option = ql.VanillaOption(ql.PlainVanillaPayoff(ql_type, K), ql.EuropeanExercise(today + days))
    option.setPricingEngine(ql.AnalyticEuropeanEngine(process))
    return {
        "price": option.NPV(), "delta": option.delta(), "gamma": option.gamma(),
        "vega": option.vega(), "rho": option.rho(), "theta": option.theta(),
    }


QL_CASES = [
    # (S, K, r, sigma, days)
    (100.0, 100.0, 0.05, 0.20, 365),
    (42.0, 40.0, 0.10, 0.20, 182),
    (49.0, 50.0, 0.05, 0.20, 140),
    (80.0, 120.0, 0.02, 0.35, 730),
    (150.0, 100.0, 0.03, 0.15, 91),
    (100.0, 100.0, -0.005, 0.60, 1825),
]


@pytest.mark.parametrize("option_type", ["call", "put"])
@pytest.mark.parametrize("S, K, r, sigma, days", QL_CASES)
def test_matches_quantlib(option_type, S, K, r, sigma, days):
    T = days / 365.0
    ql_vals = _quantlib_greeks(option_type, S, K, r, sigma, days)

    mine = {
        "price": getattr(optpricer, f"bs_{option_type}_price")(S, K, r, sigma, T),
        "delta": getattr(optpricer, f"bs_{option_type}_delta")(S, K, r, sigma, T),
        "gamma": optpricer.bs_gamma(S, K, r, sigma, T),
        "vega": optpricer.bs_vega(S, K, r, sigma, T),
        "rho": getattr(optpricer, f"bs_{option_type}_rho")(S, K, r, sigma, T),
        "theta": getattr(optpricer, f"bs_{option_type}_theta")(S, K, r, sigma, T),
    }
    # Phase 3 checkpoint: agreement with QuantLib to about 1e-8.
    for key in mine:
        assert mine[key] == pytest.approx(ql_vals[key], rel=1e-8, abs=1e-8), key


# ---------------------------------------------------------------------------
# Monte Carlo bindings
# ---------------------------------------------------------------------------

ALL_VR = [
    optpricer.VarianceReduction.Plain,
    optpricer.VarianceReduction.Antithetic,
    optpricer.VarianceReduction.ControlVariate,
    optpricer.VarianceReduction.AntitheticControlVariate,
]


def test_mc_enums_and_result_type_are_exposed():
    assert optpricer.OptionType.Call != optpricer.OptionType.Put
    assert len(ALL_VR) == 4
    res = optpricer.mc_european_price(100.0, 100.0, 0.05, 0.2, 1.0, optpricer.OptionType.Call, 1000, 1)
    assert isinstance(res, optpricer.McResult)
    assert "McResult(price=" in repr(res)
    with pytest.raises(AttributeError):
        res.price = 1.0  # read-only


def test_mc_default_is_plain():
    args = (100.0, 100.0, 0.05, 0.2, 1.0, optpricer.OptionType.Call, 10000, 7)
    implicit = optpricer.mc_european_price(*args)
    explicit = optpricer.mc_european_price(*args, variance_reduction=optpricer.VarianceReduction.Plain)
    assert implicit.price == explicit.price and implicit.std_error == explicit.std_error


@pytest.mark.parametrize("vr", ALL_VR)
@pytest.mark.parametrize("option_type", [optpricer.OptionType.Call, optpricer.OptionType.Put])
def test_mc_matches_closed_form_within_4_se(vr, option_type):
    S, K, r, sigma, T = 42.0, 40.0, 0.10, 0.20, 0.5
    res = optpricer.mc_european_price(S, K, r, sigma, T, option_type, 200_000, 2026, vr)
    exact = (optpricer.bs_call_price if option_type == optpricer.OptionType.Call else optpricer.bs_put_price)(S, K, r, sigma, T)
    assert abs(res.price - exact) < 4.0 * res.std_error


def test_mc_variance_reduction_ordering():
    # Hull's in-the-money call: each method should beat the previous one at equal cost.
    se = [optpricer.mc_european_price(42.0, 40.0, 0.10, 0.20, 0.5, optpricer.OptionType.Call, 100_000, 42, vr).std_error
          for vr in ALL_VR]
    assert se[0] > se[1] > se[2] > se[3]


def test_mc_invalid_inputs_raise_value_error():
    with pytest.raises(ValueError):
        optpricer.mc_european_price(100.0, 100.0, 0.05, -0.2, 1.0, optpricer.OptionType.Call, 1000, 1)
    with pytest.raises(ValueError):
        optpricer.mc_european_price(100.0, 100.0, 0.05, 0.2, 1.0, optpricer.OptionType.Call, 1, 1)


# ---------------------------------------------------------------------------
# Finite-difference bindings
# ---------------------------------------------------------------------------

def test_fd_european_matches_closed_form():
    res = optpricer.fd_price(42.0, 40.0, 0.10, 0.20, 0.5, optpricer.OptionType.Call)  # defaults: European, CN, 400 x 400
    assert isinstance(res, optpricer.FdResult)
    assert res.price == pytest.approx(optpricer.bs_call_price(42.0, 40.0, 0.10, 0.20, 0.5), abs=5e-3)
    assert res.delta == pytest.approx(optpricer.bs_call_delta(42.0, 40.0, 0.10, 0.20, 0.5), abs=5e-4)
    assert res.gamma == pytest.approx(optpricer.bs_gamma(42.0, 40.0, 0.10, 0.20, 0.5), abs=1e-4)


def test_fd_explicit_stability_helper():
    n_min = optpricer.fd_explicit_min_time_steps(100.0, 100.0, 0.05, 0.2, 1.0, 100)
    stable = optpricer.fd_price(100.0, 100.0, 0.05, 0.2, 1.0, optpricer.OptionType.Call,
                                optpricer.ExerciseStyle.European, optpricer.FdScheme.Explicit, 100, n_min)
    unstable = optpricer.fd_price(100.0, 100.0, 0.05, 0.2, 1.0, optpricer.OptionType.Call,
                                  optpricer.ExerciseStyle.European, optpricer.FdScheme.Explicit, 100, n_min // 2)
    assert stable.price == pytest.approx(optpricer.bs_call_price(100.0, 100.0, 0.05, 0.2, 1.0), abs=0.05)
    assert not (math.isfinite(unstable.price) and abs(unstable.price) < 1e6)


def test_fd_invalid_inputs_raise_value_error():
    with pytest.raises(ValueError):
        optpricer.fd_price(100.0, 100.0, 0.05, 0.2, 1.0, optpricer.OptionType.Put, n_space=2)


def _quantlib_american_put(S, K, r, sigma, days):
    ql = pytest.importorskip("QuantLib")
    today = ql.Date(15, ql.January, 2026)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()
    process = ql.BlackScholesMertonProcess(
        ql.QuoteHandle(ql.SimpleQuote(S)),
        ql.YieldTermStructureHandle(ql.FlatForward(today, 0.0, dc, ql.Continuous)),
        ql.YieldTermStructureHandle(ql.FlatForward(today, r, dc, ql.Continuous)),
        ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today, ql.NullCalendar(), sigma, dc)),
    )
    option = ql.VanillaOption(ql.PlainVanillaPayoff(ql.Option.Put, K), ql.AmericanExercise(today, today + days))
    # QuantLib's own finite-difference engine on a fine 2000 x 2000 grid as the reference.
    option.setPricingEngine(ql.FdBlackScholesVanillaEngine(process, 2000, 2000))
    return option.NPV()


# Phase 5 checkpoint: the American put agrees with QuantLib. Tolerance 3e-3: our 800 x 800
# grid applies the early-exercise constraint by projection after each time step, which is
# first-order accurate in time; the measured differences are ~1e-3.
@pytest.mark.parametrize("S, K, r, sigma, days", [
    (50.0, 50.0, 0.10, 0.40, 152),    # Hull's American put example (5 months)
    (100.0, 100.0, 0.05, 0.20, 365),
    (90.0, 100.0, 0.05, 0.30, 365),
    (110.0, 100.0, 0.03, 0.25, 730),
    (40.0, 50.0, 0.06, 0.20, 182),    # deep ITM: exercise immediately, value = K - S
])
def test_fd_american_put_matches_quantlib(S, K, r, sigma, days):
    T = days / 365.0
    mine = optpricer.fd_price(S, K, r, sigma, T, optpricer.OptionType.Put,
                              optpricer.ExerciseStyle.American, optpricer.FdScheme.CrankNicolson, 800, 800).price
    assert mine == pytest.approx(_quantlib_american_put(S, K, r, sigma, days), abs=3e-3)
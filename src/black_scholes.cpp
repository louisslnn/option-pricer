#include <optpricer/normal.hpp>
#include <optpricer/black_scholes.hpp>
#include <stdexcept>
#include <cmath>

namespace optpricer {

    namespace {

        double d1(double S, double K, double r, double sigma, double T) {
            // Interests can be negative, no need to check them
            if (S <= 0 || K <= 0 || sigma <= 0 || T <= 0) throw std::invalid_argument("S, K, sigma and T should be strictly positive.");

            return (std::log(S / K) + (r + 0.5 * sigma * sigma) * T) / (sigma * std::sqrt(T));
        }

        double d2(double S, double K, double r, double sigma, double T) {
            return d1(S, K, r, sigma, T) - sigma * std::sqrt(T);
        }

    }

    double bs_call_price(double S, double K, double r, double sigma, double T) {
        return S * norm_cdf(d1(S, K, r, sigma, T)) - K * std::exp(-r * T) * norm_cdf(d2(S, K, r, sigma, T));
    }

    double bs_put_price(double S, double K, double r, double sigma, double T) {
        return K * std::exp(-r * T) * norm_cdf(-d2(S, K, r, sigma, T)) - S * norm_cdf(-d1(S, K, r, sigma, T));
    }

    double bs_call_delta(double S, double K, double r, double sigma, double T) {
        return norm_cdf(d1(S, K, r, sigma, T));
    }

    double bs_put_delta(double S, double K, double r, double sigma, double T) {
        return -norm_cdf(-d1(S, K, r, sigma, T));
    }

    double bs_gamma(double S, double K, double r, double sigma, double T) {
        return norm_pdf(d1(S, K, r, sigma, T)) / (S * sigma * std::sqrt(T));
    }

    double bs_vega(double S, double K, double r, double sigma, double T) {
        return S * norm_pdf(d1(S, K, r, sigma, T)) * std::sqrt(T); 
    }

    double bs_call_rho(double S, double K, double r, double sigma, double T) {
        return T * K * std::exp(-r * T) * norm_cdf(d2(S, K, r, sigma, T));
    }

    double bs_put_rho(double S, double K, double r, double sigma, double T) {
        return (norm_cdf(d2(S, K, r, sigma, T)) - 1) * T * K * std::exp(-r * T);
    }

    double bs_call_theta(double S, double K, double r, double sigma, double T) {
        return -0.5 * sigma * S * norm_pdf(d1(S, K, r, sigma, T)) / std::sqrt(T) - r * K * std::exp(-r * T) * norm_cdf(d2(S, K, r, sigma, T));
    }

    double bs_put_theta(double S, double K, double r, double sigma, double T) {
        return -0.5 * sigma * S * norm_pdf(d1(S, K, r, sigma, T)) / std::sqrt(T) + r * K * std::exp(-r * T) * norm_cdf(-d2(S, K, r, sigma, T));
    }

}
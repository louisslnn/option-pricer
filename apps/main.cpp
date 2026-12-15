#include <iostream>
#include <optpricer/version.hpp>
#include <optpricer/normal.hpp>
#include <optpricer/black_scholes.hpp>

int main() {

    std::cout << "Call delta: " << optpricer::bs_call_delta(42, 40, 0.10, 0.20, 0.5) << '\n';
    std::cout << "Put delta: " << optpricer::bs_put_delta(42, 40, 0.10, 0.20, 0.5) << '\n';
    std::cout << "Gamma: " << optpricer::bs_gamma(42, 40, 0.10, 0.20, 0.5) << '\n';
    std::cout << "Vega: " << optpricer::bs_vega(42, 40, 0.10, 0.20, 0.5) << '\n';

    return 0;
}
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
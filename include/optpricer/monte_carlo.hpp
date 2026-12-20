#pragma once

#include <cstddef>
#include <cstdint>

namespace optpricer {

enum class OptionType { Call, Put };

enum class VarianceReduction { None, Antithetic, ControlVariate, AntitheticControlVariate };

struct McResult {
    double price;
    double std_error;
};

McResult mc_european_price(double S, double K, double r, double sigma, double T, OptionType type, std::size_t n_paths, std::uint64_t seed,
VarianceReduction vr = VarianceReduction::None);

}
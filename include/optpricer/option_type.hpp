#pragma once

namespace optpricer {

// Which payoff to price. Shared by the Monte Carlo and finite-difference pricers.
enum class OptionType { Call, Put };

}  // namespace optpricer
#include <optpricer/normal.hpp>
#include <cmath>

namespace optpricer {

    constexpr double PI = 3.14159265358979323846;

    double norm_pdf(double x) {
        return std::exp(-x * x / 2) / std::sqrt(2 * PI);
    }

    double norm_cdf(double x) {
        return 0.5 * std::erfc(-x / std::sqrt(2));
    }

}
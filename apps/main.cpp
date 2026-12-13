#include <iostream>
#include <optpricer/version.hpp>
#include <optpricer/normal.hpp>

int main() {
    std::cout << "optpricer v" << optpricer::norm_cdf(0) << '\n';

    std::cout << "PDF(0): " << optpricer::norm_pdf(0) << '\n';
    std::cout << "CDF(0): " << optpricer::norm_cdf(0) << '\n';
    std::cout << "CDF(1.96): " << optpricer::norm_cdf(1.96) << '\n';
    std::cout << "CDF(-1.96): " << optpricer::norm_cdf(-1.96) << '\n';

    return 0;
}
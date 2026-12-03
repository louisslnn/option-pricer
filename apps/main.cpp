#include <iostream>
#include <optpricer/version.hpp>

int main() {
    std::cout << "optpricer v" << optpricer::version() << std::endl;
    return 0;
}
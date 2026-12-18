#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <optpricer/normal.hpp>
#include <optpricer/black_scholes.hpp>
#include <optpricer/version.hpp>

namespace py = pybind11;

PYBIND11_MODULE(_core, m) {       
    m.doc() = "optpricer C++ engine";

    m.attr("__version__") = optpricer::version();

    m.def("norm_cdf",                           // the name Python will see
          py::vectorize(&optpricer::norm_cdf),  // the C++ function, made NumPy-aware
          py::arg("x"));                        // keyword name, so norm_cdf(x=1.0) works
    
    m.def("norm_pdf",
           py::vectorize(&optpricer::norm_pdf),
           py::arg("x"));

    m.def("bs_call_price",
           py::vectorize(&optpricer::bs_call_price),
           py::arg("S"), py::arg("K"), py::arg("r"), py::arg("sigma"), py::arg("T"));

    m.def("bs_put_price",
           py::vectorize(&optpricer::bs_put_price),
           py::arg("S"), py::arg("K"), py::arg("r"), py::arg("sigma"), py::arg("T"));

    m.def("bs_call_delta",
           py::vectorize(&optpricer::bs_call_delta),
           py::arg("S"), py::arg("K"), py::arg("r"), py::arg("sigma"), py::arg("T"));

    m.def("bs_put_delta",
           py::vectorize(&optpricer::bs_put_delta),
           py::arg("S"), py::arg("K"), py::arg("r"), py::arg("sigma"), py::arg("T"));

    m.def("bs_gamma",
           py::vectorize(&optpricer::bs_gamma),
           py::arg("S"), py::arg("K"), py::arg("r"), py::arg("sigma"), py::arg("T"));

    m.def("bs_vega",
           py::vectorize(&optpricer::bs_vega),
           py::arg("S"), py::arg("K"), py::arg("r"), py::arg("sigma"), py::arg("T"));

    m.def("bs_call_rho",
           py::vectorize(&optpricer::bs_call_rho),
           py::arg("S"), py::arg("K"), py::arg("r"), py::arg("sigma"), py::arg("T"));

    m.def("bs_put_rho",
           py::vectorize(&optpricer::bs_put_rho),
           py::arg("S"), py::arg("K"), py::arg("r"), py::arg("sigma"), py::arg("T"));

    m.def("bs_call_theta",
           py::vectorize(&optpricer::bs_call_theta),
           py::arg("S"), py::arg("K"), py::arg("r"), py::arg("sigma"), py::arg("T"));

    m.def("bs_put_theta",
           py::vectorize(&optpricer::bs_put_theta),
           py::arg("S"), py::arg("K"), py::arg("r"), py::arg("sigma"), py::arg("T"));
}
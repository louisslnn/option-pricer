#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>

#include <optpricer/normal.hpp>
#include <optpricer/black_scholes.hpp>
#include <optpricer/monte_carlo.hpp>
#include <optpricer/finite_difference.hpp>
#include <optpricer/version.hpp>

#include <string>

namespace py = pybind11;

PYBIND11_MODULE(_core, m) {
    m.doc() = "optpricer C++ engine";

    m.attr("__version__") = optpricer::version();

    // ---- Normal distribution ----
    m.def("norm_cdf",                           // the name Python will see
          py::vectorize(&optpricer::norm_cdf),  // the C++ function, made NumPy-aware
          py::arg("x"));                        // keyword name, so norm_cdf(x=1.0) works

    m.def("norm_pdf",
          py::vectorize(&optpricer::norm_pdf),
          py::arg("x"));

    // ---- Black-Scholes closed form: prices and Greeks ----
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

    // ---- Monte Carlo ----
    // C++ enums become Python enums: optpricer.OptionType.Call, optpricer.OptionType.Put.
    py::enum_<optpricer::OptionType>(m, "OptionType")
        .value("Call", optpricer::OptionType::Call)
        .value("Put", optpricer::OptionType::Put);

    // "None" is a reserved word in Python (VarianceReduction.None would be a syntax error),
    // so the plain method is exposed as VarianceReduction.Plain.
    py::enum_<optpricer::VarianceReduction>(m, "VarianceReduction")
        .value("Plain", optpricer::VarianceReduction::None)
        .value("Antithetic", optpricer::VarianceReduction::Antithetic)
        .value("ControlVariate", optpricer::VarianceReduction::ControlVariate)
        .value("AntitheticControlVariate", optpricer::VarianceReduction::AntitheticControlVariate);

    // The C++ struct becomes a small read-only Python class: res.price, res.std_error.
    py::class_<optpricer::McResult>(m, "McResult")
        .def_readonly("price", &optpricer::McResult::price)
        .def_readonly("std_error", &optpricer::McResult::std_error)
        .def("__repr__", [](const optpricer::McResult& res) {
            return "McResult(price=" + std::to_string(res.price) +
                   ", std_error=" + std::to_string(res.std_error) + ")";
        });

    m.def("mc_european_price", &optpricer::mc_european_price,
          py::arg("S"), py::arg("K"), py::arg("r"), py::arg("sigma"), py::arg("T"),
          py::arg("option_type"), py::arg("n_paths"), py::arg("seed"),
          py::arg("variance_reduction") = optpricer::VarianceReduction::None,
          // Release Python's global interpreter lock (GIL) while simulating, so other
          // Python threads can run in parallel with a long simulation.
          py::call_guard<py::gil_scoped_release>(),
          "European option price by Monte Carlo under Black-Scholes. "
          "Returns McResult(price, std_error).");

    // ---- Finite differences ----
    py::enum_<optpricer::ExerciseStyle>(m, "ExerciseStyle")
        .value("European", optpricer::ExerciseStyle::European)
        .value("American", optpricer::ExerciseStyle::American);

    py::enum_<optpricer::FdScheme>(m, "FdScheme")
        .value("Explicit", optpricer::FdScheme::Explicit)
        .value("Implicit", optpricer::FdScheme::Implicit)
        .value("CrankNicolson", optpricer::FdScheme::CrankNicolson);

    py::class_<optpricer::FdResult>(m, "FdResult")
        .def_readonly("price", &optpricer::FdResult::price)
        .def_readonly("delta", &optpricer::FdResult::delta)
        .def_readonly("gamma", &optpricer::FdResult::gamma)
        .def("__repr__", [](const optpricer::FdResult& res) {
            return "FdResult(price=" + std::to_string(res.price) +
                   ", delta=" + std::to_string(res.delta) +
                   ", gamma=" + std::to_string(res.gamma) + ")";
        });

    m.def("fd_price", &optpricer::fd_price,
          py::arg("S"), py::arg("K"), py::arg("r"), py::arg("sigma"), py::arg("T"),
          py::arg("option_type"),
          py::arg("exercise") = optpricer::ExerciseStyle::European,
          py::arg("scheme") = optpricer::FdScheme::CrankNicolson,
          py::arg("n_space") = 400, py::arg("n_time") = 400,
          py::call_guard<py::gil_scoped_release>(),
          "Price (and grid delta and gamma) of a European or American option by solving the "
          "Black-Scholes PDE with finite differences. Returns FdResult(price, delta, gamma).");

    m.def("fd_explicit_min_time_steps", &optpricer::fd_explicit_min_time_steps,
          py::arg("S"), py::arg("K"), py::arg("r"), py::arg("sigma"), py::arg("T"), py::arg("n_space"),
          "Smallest number of time steps for which the explicit scheme is stable.");
}

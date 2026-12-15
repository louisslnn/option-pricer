#pragma once

namespace optpricer {

    double bs_call_price(double S, double K, double r, double sigma, double T);
    double bs_put_price(double S, double K, double r, double sigma, double T);
    double bs_call_delta(double S, double K, double r, double sigma, double T);
    double bs_put_delta(double S, double K, double r, double sigma, double T);
    double bs_gamma(double S, double K, double r, double sigma, double T);
    double bs_vega(double S, double K, double r, double sigma, double T);
    double bs_call_rho(double S, double K, double r, double sigma, double T);
    double bs_put_rho(double S, double K, double r, double sigma, double T);
    double bs_call_theta(double S, double K, double r, double sigma, double T);
    double bs_put_theta(double S, double K, double r, double sigma, double T);
    
}
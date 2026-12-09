#include <cmath>
#include <iostream>

#include <gsl/gsl_integration.h>

#include "kariba/Cyclosyn.hpp"
#include "kariba/Radiation.hpp"
#include "kariba/constants.hpp"

namespace kariba {

Cyclosyn::~Cyclosyn() { }

//! This constructor initializes the arrays and interpolations. In this case,
//! calculations are done in frequency space, not in photon energies.
Cyclosyn::Cyclosyn(size_t size, double dlogp_el_integration) : Radiation(size),
    dlogp_el_integration(dlogp_el_integration) {
    
    if (!(dlogp_el_integration > 0.0) || !std::isfinite(dlogp_el_integration))
        throw std::invalid_argument("dlogp_el_integration must be finite and > 0");

    en_phot_obs.resize(en_phot_obs.size() * 2, 0.0);
    num_phot_obs.resize(num_phot_obs.size() * 2, 0.0);
    cyclosyn_absorption_rate.resize(size, 0.0);

    counterjet = false;

}

double cyclosyn_kernel(double gamma, double nu, double b) {
    double nu_c, x, emisfunc, nu_larmor, psquared;
    // this is in the synchrotron regime
    // use the approximation for the pitch angle averaged version from 
    // Aharonian, Kelner & Prosekin 2010, D7
    if (gamma > 2.) {
        nu_c = (3. * constants::charg * b * std::pow(gamma, 2.)) /
               (4. * constants::pi * constants::emgm * constants::cee);
        x = nu / nu_c;
        if (x <= 700) {
            double x13 = std::cbrt(x);   // more stable than pow(x, 1./3.)
            double x23 = x13 * x13;
            double x43 = x23 * x23;
            double t1 = 1.808 * x13 / std::sqrt(1 + 3.4 * x23);
            double t2 = 1 + 2.21 * x23  + 0.347 * x43;
            double t3 = 1 + 1.353 * x23  + 0.217 * x43;
            emisfunc = t1 * t2 / t3 * std::exp(-x);
        }
        else {
            emisfunc = 1e-305; // floor, = 0
        }
    } else {    // cyclotron regime
        nu_larmor =
            (constants::charg * b) / (2. * constants::pi * constants::emgm * constants::cee);
        x = nu / nu_larmor;
        psquared = std::pow(gamma, 2.) - 1.;
        emisfunc = (2. * psquared) / (1. + 3. * psquared) *
                   std::exp((2. * (1. - x)) / (1. + 3. * psquared));
    }
    return emisfunc;
}


//! Integrals of single particle emissivity/absorption coefficient over particle
//! distribution
double Cyclosyn::emis_integral(double nu, double gmin, double gmax, gsl_spline* eldis,
                               gsl_interp_accel* acc_eldis) {
    // integration in log rho

    const double a   = std::log(std::sqrt(gmin*gmin - 1));
    const double bnd = std::log(std::sqrt(gmax*gmax - 1));
    const double h   = dlogp_el_integration;                         // fixed resolution in ln(rho)
    const int    n   = static_cast<int>((bnd - a) / h);   // number of full panels

    auto f = [&](double lr) {
        double gamma = std::sqrt(std::exp(2*lr) + 1);
        gamma = std::min(std::max(gamma, gmin), gmax);
        double nlogp = (gamma*gamma - 1)/gamma * gsl_spline_eval(eldis, gamma, acc_eldis);
        return nlogp * cyclosyn_kernel(gamma, nu, bfield);
    };

    double sum = 0.5 * f(a);
    for (int k = 1; k <= n; ++k) sum += f(a + k*h);
    sum -= 0.5 * f(a + n*h);                        // last full node gets weight 1/2 here...
    double result = h * sum;

    // ...and the partial panel [a+n*h, bnd] uses the trapezoid rule
    double x_n  = a + n*h;
    double rest = bnd - x_n;                        // 0 <= rest < h
    result += 0.5 * rest * (f(x_n) + f(bnd));
    return result * sqrt(3.) * std::pow(constants::charg, 3) * bfield / constants::emerg;
}

double Cyclosyn::abs_integral(double nu, double gmin, double gmax, gsl_spline* derivs,
                              gsl_interp_accel* acc_derivs) {
    // integration in log rho

    const double a   = std::log(std::sqrt(gmin*gmin - 1));
    const double bnd = std::log(std::sqrt(gmax*gmax - 1));
    const double h   = dlogp_el_integration;                         // fixed resolution in ln(rho)
    const int    n   = static_cast<int>((bnd - a) / h);   // number of full panels

    auto f = [&](double lr) {
        double gamma = std::sqrt(std::exp(2*lr) + 1);
        gamma = std::min(std::max(gamma, gmin), gmax);
        double emisfunc = cyclosyn_kernel(gamma, nu, bfield);
        double pdensp2_diff_logp = gsl_spline_eval(derivs, gamma, acc_derivs);
        double fac_p = std::pow(constants::emgm * constants::cee, 3); // from p to rho
        return gamma * std::exp(lr) * emisfunc * pdensp2_diff_logp * fac_p;
    };

    double sum = 0.5 * f(a);
    for (int k = 1; k <= n; ++k) sum += f(a + k*h);
    sum -= 0.5 * f(a + n*h);                        // last full node gets weight 1/2 here...
    double result = h * sum;

    // ...and the partial panel [a+n*h, bnd] uses the trapezoid rule
    double x_n  = a + n*h;
    double rest = bnd - x_n;                        // 0 <= rest < h
    result += 0.5 * rest * (f(x_n) + f(bnd));

    double norm_em = sqrt(3.) * std::pow(constants::charg, 3) * bfield / constants::emerg;
    double norm_ab = - std::pow(nu, -2.) / (8. * constants::pi * constants::emgm);
    return result * norm_em * norm_ab;
}

//! Comoving and observed specific luminosity for the input particle distribution
void Cyclosyn::cycsyn_spectrum(double gmin, double gmax, gsl_spline* eldis,
                               gsl_interp_accel* acc_eldis, gsl_spline* eldis_diff,
                               gsl_interp_accel* acc_eldis_diff) {
    double j_emis, alpha_abs;
    // double pitch = 0.73;
    // double acons, elcons, asyn, epsasyn;
    double absfac, tau_syn, tau_syn_obs, absfac_obs;
    double dopfac_cj;

    // numerical stability of -expm1(-tau)/tau
    auto expm1tau_tau = [](double tau) { return tau < 1e-8 ? 1.0 - 0.5*tau : -std::expm1(-tau)/tau; };

    dopfac_cj = dopfac * (1. - beta * std::cos(angle)) / (1. + beta * std::cos(angle));

    size_t size = en_phot.size();
    for (size_t k = 0; k < size; k++) {
        en_phot_obs[k] = en_phot[k] * dopfac;
        if (counterjet == true) {
            en_phot_obs[k + size] = en_phot[k] * dopfac_cj;
        }
        j_emis = emis_integral(en_phot[k] / constants::herg, gmin, gmax, eldis, acc_eldis);
        alpha_abs = abs_integral(en_phot[k] / constants::herg, gmin, gmax, eldis_diff, acc_eldis_diff);

        // sanitize: NaN/inf/negative alpha -> treat as no absorption
        if (!std::isfinite(alpha_abs) || alpha_abs < 0.) alpha_abs = 0.;
        
        if (!(j_emis > 1e-150)) { // also catches NaN
            num_phot[k] = 0.; cyclosyn_absorption_rate[k] = 0.;
            num_phot_obs[k] = 0.; num_phot_obs[k + size] = 0.;
            continue;
        }
        
        cyclosyn_absorption_rate[k] = alpha_abs * constants::cee;
        
        // average path lengths
        double l_average = r * constants::pi * (geometry == "cylinder" ? 1./2. : 1./3.);
        double l_obs = l_average / dopfac;
        if (geometry == "cylinder") l_obs /= std::sin(angle); // this is spooky for theta = 0 ? 
        
        double tau     = alpha_abs * l_average;
        double tau_obs = alpha_abs * l_obs;
        
        double cross_section_circle = constants::pi * r * r;
        double projected_area       = 2. * r * z;

        num_phot[k]     = cross_section_circle * l_average * expm1tau_tau(tau) * j_emis;
        num_phot_obs[k] = projected_area * l_obs * expm1tau_tau(tau_obs) * j_emis * std::pow(dopfac, dopnum);
        
        if (counterjet) {
            double l_cj = l_obs * dopfac / dopfac_cj;
            num_phot_obs[k + size] = projected_area * l_cj * expm1tau_tau(alpha_abs * l_cj)
                                     * j_emis * std::pow(dopfac_cj, dopnum);
        } else {
            num_phot_obs[k + size] = 0.;
        }
        
    }
}

//! Methods to return the cyclosyn scale frequencies for a given Lorentz factor.
//! Returns synchrotron or larmor frequencies depending on whether input gamma is
//! greater or smaller than 2 The second method does the same thing, but it
//! checks the computed arrays and looking for the maximum value of L_nu. Unlike
//! the simple way, this accounts for the fact that the peak may be caused by
//! synchrotron self absorption rather than coinciding with the scale frequency
double Cyclosyn::nu_syn(double gamma) {
    return (3. * constants::charg * bfield * std::pow(gamma, 2.)) /
           (4. * constants::pi * constants::emgm * constants::cee);
}

double Cyclosyn::nu_syn() {
    double temp_lum = 0.;
    size_t temp = 0;
    for (size_t i = 0; i < num_phot.size(); i++) {
        if (num_phot[i] > temp_lum) {
            temp_lum = num_phot[i];
            temp = i;
        }
    }
    return en_phot[temp] / constants::herg;
}

//! Method to set up the frequency array over desired range
void Cyclosyn::set_frequency(double numin, double numax) {
    double nuinc =
        (std::log10(numax) - std::log10(numin)) / static_cast<double>(en_phot.size() - 1);

    for (size_t i = 0; i < en_phot.size(); i++) {
        en_phot[i] =
            std::pow(10., std::log10(numin) + static_cast<double>(i) * nuinc) * constants::herg;
    }
}

//! Method to set magnetic field
void Cyclosyn::set_bfield(double b) { bfield = b; }

//! Method to set the particle mass
void Cyclosyn::set_mass(double mass) { mass_gr = mass; }

void Cyclosyn::test() {
    std::cout << "Bfield: " << bfield << " r: " << r << " z: " << z << " v.angle: " << angle
              << " speed: " << beta << " delta: " << dopfac << " particle mass: " << mass_gr
              << "\n";
}

}    // namespace kariba

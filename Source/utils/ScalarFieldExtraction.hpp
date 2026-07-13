/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef SCALARFIELDEXTRACTION_HPP_
#define SCALARFIELDEXTRACTION_HPP_

#include "SphericalExtraction.hpp"
#include "UserVariables.hpp"

//! Extracts the complex scalar field phi on spherical shells at specified radii
//! and decomposes it into spin-weight-0 spherical harmonic modes.
/*!
   Mirrors WeylExtraction but for a spin-weight-0 complex scalar field.
   phi (real part) and phi_Im are read directly from the evolution grid,
   so no diagnostic computation step is required before calling this.
*/
class ScalarFieldExtraction : public SphericalExtraction
{
  public:
    //! Constructor
    ScalarFieldExtraction(const spherical_extraction_params_t &a_params,
                          double a_dt, double a_time, bool a_first_step,
                          double a_restart_time = 0.0)
        : SphericalExtraction(a_params, a_dt, a_time, a_first_step,
                              a_restart_time)
    {
        // phi (real part) and phi_Im are evolution variables — no need to
        // compute a diagnostic quantity first
        add_var(c_phi,    VariableType::evolution);
        add_var(c_phi_Im, VariableType::evolution);
    }

    //! Old constructor: assumes called in specificPostTimeStep so first step
    //! is when m_time == m_dt
    ScalarFieldExtraction(const spherical_extraction_params_t &a_params,
                          double a_dt, double a_time,
                          double a_restart_time = 0.0)
        : ScalarFieldExtraction(a_params, a_dt, a_time, (a_dt == a_time),
                                a_restart_time)
    {
    }

    //! Execute the query
    void execute_query(AMRInterpolator<Lagrange<4>> *a_interpolator)
    {
        // Interpolate phi and phi_Im onto the extraction spheres
        extract(a_interpolator);

        if (m_params.write_extraction)
            write_extraction(m_params.extraction_file_prefix);

        // Storage for mode integrals (one pair of Re/Im vectors per mode)
        std::vector<std::pair<std::vector<double>, std::vector<double>>>
            mode_integrals(m_num_modes);

        // Normalise by r (same convention as Weyl extraction)
        auto normalised_phi_complex =
            [](std::vector<double> phi_reim, double r, double, double) {
                return std::make_pair(r * phi_reim[0], r * phi_reim[1]);
            };

        // Decompose into spin-weight-0 spherical harmonic modes
        for (int imode = 0; imode < m_num_modes; ++imode)
        {
            const auto &mode = m_modes[imode];
            constexpr int es = 0; // spin weight 0 for a scalar field
            add_mode_integrand(es, mode.first, mode.second,
                               normalised_phi_complex, mode_integrals[imode]);
        }

        integrate();

        for (int imode = 0; imode < m_num_modes; ++imode)
        {
            const auto &mode = m_modes[imode];
            std::string integrals_filename = m_params.integral_file_prefix +
                                             std::to_string(mode.first) +
                                             std::to_string(mode.second);
            std::vector<std::vector<double>> integrals_for_writing = {
                std::move(mode_integrals[imode].first),
                std::move(mode_integrals[imode].second)};
            std::vector<std::string> labels = {"integral Re", "integral Im"};
            write_integrals(integrals_filename, integrals_for_writing, labels);
        }
    }
};

#endif /* SCALARFIELDEXTRACTION_HPP_ */

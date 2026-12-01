/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef SIMULATIONPARAMETERS_HPP_
#define SIMULATIONPARAMETERS_HPP_

// General includes
#include "GRParmParse.hpp"
#include "SimulationParametersBase.hpp"

// Problem specific includes:
#include "ArrayTools.hpp"
#include "ComplexPotential.hpp"

// Problem specific(from robin) includes:
#include "BosonStarParams.hpp"
//#include "ComplexPotential.hpp"

#ifdef USE_AHFINDER
#include "AHInitialGuess.hpp"
#endif

class SimulationParameters : public SimulationParametersBase
{
public:
    SimulationParameters(GRParmParse &pp) : SimulationParametersBase(pp)
    {
        readParams(pp);
        check_params();
    }

    void readParams(GRParmParse &pp)
    {
        pp.load("G_Newton", m_G_Newton);
        pp.load("use_experimental_gauge", m_use_experimental_gauge, false);

        // Boson star properties
        pp.load("BS_amplitude",  bosonstar_params.BS_amplitude);
        pp.load("BS_phase",      bosonstar_params.BS_phase, 0.0);
        pp.load("BS_eigen",      bosonstar_params.BS_eigen, 0);
        pp.load("BS_gridpoints", bosonstar_params.BS_gridpoints, 400000);

        // Potential params
        pp.load("scalar_mass",   potential_params.scalar_mass, 1.0);
        pp.load("phi4_coeff",    potential_params.phi4_coeff, 0.0);
        pp.load("eta2",          potential_params.eta2, 0.0);
        pp.load("solitonic",     potential_params.solitonic, false);
        pp.load("sigma_soliton", potential_params.sigma_soliton, 0.02);

        // Binary / configuration params
        pp.load("binary",            bosonstar_params.binary, false);
        pp.load("binary_separation", bosonstar_params.binary_separation, 0.0);
        pp.load("binary_rapidity",   bosonstar_params.binary_rapidity, 0.0);
        pp.load("binary_centre",     bosonstar_params.binary_centre, {0.5 * L, 0.5 * L});
        pp.load("binary_type",       bosonstar_params.binary_type, {0, 0});
        pp.load("BH_mass",           bosonstar_params.BH_mass, 0.0);
        pp.load("BH_override",       bosonstar_params.BH_override, false);

        pp.load("antiboson",         bosonstar_params.antiboson, false);
        pp.load("G_Newton",          bosonstar_params.Newtons_constant, 1.0);
        pp.load("print_asymptotics", bosonstar_params.print_asymptotics, false);


        // BubbleTaggingCriterion regridding
        pp.load("regrid_threshold_phi", regrid_threshold_phi, 1.);
        pp.load("regrid_threshold_chi", regrid_threshold_chi, 1.);
        pp.load("amr_manual_cap", m_amr_manual_cap, 10);

        // Forced-refinement boxes: each entry of amr_extraction_size is the
        // side of a square centred on 'center' which is guaranteed to be
        // resolved at the corresponding entry of amr_extraction_level, e.g.
        //   amr_extraction_size  = 64 32
        //   amr_extraction_level = 2  3
        // gives a 64-wide square at level 2 with a 32-wide square at level 3
        // nested inside it. The number of boxes is inferred from the number of
        // entries; omitting amr_extraction_size switches the feature off.
        m_num_amr_extraction_boxes =
            pp.contains("amr_extraction_size")
                ? pp.countval("amr_extraction_size")
                : 0;
        const int num_amr_extraction_levels =
            pp.contains("amr_extraction_level")
                ? pp.countval("amr_extraction_level")
                : 0;
        // Checked before loading: getarr would otherwise abort with a much
        // less helpful message, and a missing level list would silently
        // default to 0 and leave every box doing nothing.
        check_parameter("amr_extraction_level", num_amr_extraction_levels,
                        num_amr_extraction_levels ==
                            m_num_amr_extraction_boxes,
                        "must have the same number of entries as "
                        "amr_extraction_size");
        pp.load("amr_extraction_size", m_amr_extraction_size,
                m_num_amr_extraction_boxes, 0.);
        pp.load("amr_extraction_level", m_amr_extraction_level,
                m_num_amr_extraction_boxes, 0);

        pp.load("regrid_wall_width", m_regrid_wall_width, 3.);
        pp.load("wall_min_regrid_level", m_wall_min_regrid_level, 3);
        pp.load("away_max_regrid_level", m_away_max_regrid_level, 0);

        // RH horizon finder
        pp.load("RH_activate", m_RH_activate, false);
        pp.load("RH_num_horizons", m_RH_num_horizons, 0);
        pp.load("RH_initial_radii", m_RH_initial_radii, m_RH_num_horizons, 1.0);
        pp.load("RH_initial_centre", m_RH_initial_centre, m_RH_num_horizons, 0.0);
        pp.load("RH_num_points",      m_RH_num_points,      m_RH_num_horizons, 100);
        pp.load("RH_level",           m_RH_level,           m_RH_num_horizons, 0);
        pp.load("RH_time_step_freq",  m_RH_time_step_freq,  m_RH_num_horizons, 1);
        pp.load("RH_newton_crit",     m_RH_newton_crit,     m_RH_num_horizons, 0.0);
        pp.load("RH_chase_speeds",    m_RH_chase_speeds,    m_RH_num_horizons, 1.0);
        pp.load("RH_start_times",     m_RH_start_times,     m_RH_num_horizons, 0.0);

        // Do we want Weyl extraction, puncture tracking and constraint norm
        // calculation?
        pp.load("activate_extraction", activate_extraction, false);

        // Mass extraction
        pp.load("activate_mass_extraction", activate_mass_extraction, 0);
        pp.load("num_mass_extraction_radii",
                mass_extraction_params.num_extraction_radii, 1);
        pp.load("mass_extraction_levels",
                mass_extraction_params.extraction_levels,
                mass_extraction_params.num_extraction_radii, 0);
        pp.load("mass_extraction_radii",
                mass_extraction_params.extraction_radii,
                mass_extraction_params.num_extraction_radii, 0.1);
        pp.load("num_points_phi_mass", mass_extraction_params.num_points_phi,
                2);
        pp.load("num_points_theta_mass",
                mass_extraction_params.num_points_theta, 4);
        pp.load("mass_extraction_center",
                mass_extraction_params.extraction_center,
                {0.0, 0.0});


#ifdef USE_AHFINDER
        // pp.load("AH_set_origins_to_punctures", AH_set_origins_to_punctures,
        //         false);
        //
        // double guess1, guess2;
        // pp.load("AH_1_initial_guess", guess1, 0.5 * bh1_params.mass);
        // pp.load("AH_2_initial_guess", guess2, 0.5 * bh2_params.mass);
        //
        // double r_x_1 = guess1, r_y_1 = guess1;
        // double r_x_2 = guess2, r_y_2 = guess2;
        //
        // double vel1 = bh1_params.momentum[0], vel2 = bh2_params.momentum[0];
        // double contraction1 = sqrt(1. - vel1 * vel1),
        //        contraction2 = sqrt(1. - vel2 * vel2);
        //
        // double ah1_ellipsoid_contraction, ah2_ellipsoid_contraction;
        // pp.load("AH_1_ellipsoid_contraction", ah1_ellipsoid_contraction,
        //         contraction1);
        // pp.load("AH_2_ellipsoid_contraction", ah2_ellipsoid_contraction,
        //         contraction2);
        //
        // r_x_1 *= ah1_ellipsoid_contraction;
        // r_x_2 *= ah2_ellipsoid_contraction;
        //
        // AH_1_initial_guess_ellipsoid.set_params(r_x_1, r_y_1);
        // AH_2_initial_guess_ellipsoid.set_params(r_x_2, r_y_2);
#endif
    }

    void check_params()
    {
        for (int ibox = 0; ibox < m_num_amr_extraction_boxes; ++ibox)
        {
            check_parameter("amr_extraction_size", m_amr_extraction_size[ibox],
                            m_amr_extraction_size[ibox] >= 0.,
                            "must be non-negative");
            check_parameter("amr_extraction_level",
                            m_amr_extraction_level[ibox],
                            m_amr_extraction_level[ibox] >= 0 &&
                                m_amr_extraction_level[ibox] <= max_level,
                            "must be between 0 and max_level");
        }

        // Reflecting at the collision plane maps w -> -w, so for a boson -
        // antiboson pair phi(-x) = conj(phi(x)): phi_Im and Pi_Im are odd in x.
        // For identical stars they are even.
        if (bosonstar_params.binary &&
            boundary_params.lo_boundary[0] == BoundaryConditions::REFLECTIVE_BC)
        {
            const int parity_Im = bosonstar_params.antiboson
                                      ? (int)BoundaryConditions::ODD_X
                                      : (int)BoundaryConditions::EVEN;
            check_parameter("vars_parity[c_phi_Im]",
                            boundary_params.vars_parity[c_phi_Im],
                            boundary_params.vars_parity[c_phi_Im] == parity_Im,
                            "must be 1 if antiboson, else 0, when reflecting "
                            "in x");
            check_parameter("vars_parity[c_Pi_Im]",
                            boundary_params.vars_parity[c_Pi_Im],
                            boundary_params.vars_parity[c_Pi_Im] == parity_Im,
                            "must be 1 if antiboson, else 0, when reflecting "
                            "in x");
            check_parameter("BS_phase", bosonstar_params.BS_phase,
                            !bosonstar_params.antiboson ||
                                bosonstar_params.BS_phase == 0.,
                            "must be 0 for antiboson when reflecting in x");
        }
    }

    // tagging
    bool activate_extraction;

    // For PhiAndK regridding
    double m_threshold_phi, m_threshold_K, m_threshold_rho, m_regrid_wall_width;
    int m_wall_min_regrid_level, m_away_max_regrid_level;

    // Layer regridding
    bool m_do_layer_tagging;
    double y_regrid_lim;

    BosonStar_params_t bosonstar_params;
    Potential::params_t potential_params;

    // // Collection of parameters necessary for initial conditions
    // BoostedBH::params_t bh1_params;
    // BoostedBH::params_t bh2_params;

    double m_G_Newton;
    bool m_use_experimental_gauge;
    int activate_mass_extraction;
    extraction_params_t mass_extraction_params;

    // Tagging thresholds
    Real regrid_threshold_phi, regrid_threshold_chi;
    int m_amr_manual_cap;

    // Forced-refinement boxes
    int m_num_amr_extraction_boxes;
    std::vector<double> m_amr_extraction_size;
    std::vector<int> m_amr_extraction_level;

    // RH horizon finder
    bool m_RH_activate;
    int m_RH_num_horizons;
    std::vector<double> m_RH_initial_radii;
    std::vector<double> m_RH_initial_centre; // x-coord per surface (y=0 by symmetry)
    std::vector<int> m_RH_num_points;         // angular sampling points per surface
    std::vector<int> m_RH_level;             // AMR level each surface runs on
    std::vector<int> m_RH_time_step_freq;    // chase iterations per update call
    std::vector<double> m_RH_newton_crit;    // switch to Newton below this expansion_error
    std::vector<double> m_RH_chase_speeds;   // per-surface multiplier on the courant chase step
    std::vector<double> m_RH_start_times;   // simulation time before which a surface is dormant

#ifdef USE_AHFINDER
    AHInitialGuessEllipsoid AH_1_initial_guess_ellipsoid;
    AHInitialGuessEllipsoid AH_2_initial_guess_ellipsoid;
    bool AH_set_origins_to_punctures;
#endif
};
#endif /* SIMULATIONPARAMETERS_HPP_ */

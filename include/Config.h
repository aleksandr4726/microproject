#pragma once
#include <string>
#include <cstdint>

enum class InitPacking {
    JitteredGrid,
    FCC,
    HaltonRadial
};

struct Config {
    double radius0 = 0.45;
    double spacing = 0.03;
    double h_factor = 1.30;

    double dt = 1.0e-4;
    double tf = 1.0;
    int output_every = 50;

    double velocity = 5.0;
    double entry_angle_deg = 30.0;
    double z0 = 8000.0;
    bool center_for_visualization = true;

    std::string output_dir = "output_sph_full";

    double rho0 = 1000.0;
    double c0 = 60.0;
    double gamma = 7.0;
    double p_min = 0.0;

    bool use_artificial_viscosity = true;
    double alpha_art_visc = 0.03;
    double beta_art_visc = 0.00;

    bool use_delta_sph = true;
    double delta_sph = 0.08;
    double delta_eps_h2 = 0.01;

    double gx = 0.0;
    double gy = 0.0;
    double gz = -9.81;

    double nu_liquid = 1.0e-6;
    double nu_solid  = 5.0e-4;

    bool use_xsph = true;
    double xsph_eps_liquid = 0.02;
    double xsph_eps_solid  = 0.20;

    double melting_temp = 273.15;
    double latent_heat = 334000.0;
    double cp_solid = 2100.0;
    double cp_liquid = 4180.0;
    double k_solid = 2.2;
    double k_liquid = 0.6;
    double initial_temp = 268.15;

    bool heat_on_surface = true;
    double total_heat_power = 600.0;
    double q_back = 0.15;
    double front_power = 1.5;

    int surface_neighbor_threshold = 38;

    bool remove_fully_melted = true;
    double removal_liquid_fraction = 0.999;
    double max_evaporative_overheat = 15.0;

    bool enable_ground = false;
    double ground_z = 0.0;
    double ground_k = 50000.0;
    double ground_c = 200.0;
    double ground_friction = 0.2;

    InitPacking init_packing = InitPacking::HaltonRadial;
    double jitter_amp = 0.12;
    std::uint32_t init_seed = 1;
};

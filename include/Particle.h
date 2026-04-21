#pragma once
#include <cstdint>
#include "Vec3.h"

struct Particle {
    Vec3 pos{0,0,0};
    Vec3 vel{0,0,0};
    Vec3 acc{0,0,0};

    double mass = 0.0;
    double rho = 0.0;
    double pressure = 0.0;

    double enthalpy = 0.0;
    double temperature = 0.0;
    double liquid_fraction = 0.0;

    double nu = 0.0;
    double mu = 0.0;
    double k = 0.0;

    std::uint8_t surface = 0;
    std::uint8_t active = 1;
    std::uint8_t detached = 0;

    Vec3 ref_pos{0,0,0};
};

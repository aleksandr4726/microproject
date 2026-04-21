#pragma once
#include <vector>
#include "Config.h"
#include "Particle.h"

namespace Initializer {
    std::vector<Particle> createSnowball(const Config& cfg);
}

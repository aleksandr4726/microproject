#pragma once
#include <string>
#include <vector>
#include "Particle.h"

namespace VTUWriter {
    void writeFrame(const std::string& output_dir,
                    int frame_id,
                    const std::vector<Particle>& particles,
                    double center_z,
                    double total_heat_power);
}

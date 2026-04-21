#pragma once
#include <vector>
#include <unordered_map>
#include <cstdint>
#include "Particle.h"

class NeighborSearch {
public:
    void build(const std::vector<Particle>& particles, double cell_size, double support_radius);
    const std::vector<int>& neighbors(int i) const { return neighbors_[i]; }
    int neighborCount(int i) const { return static_cast<int>(neighbors_[i].size()); }

private:
    double cell_size_ = 1.0;
    double support_ = 1.0;
    std::unordered_map<std::int64_t, std::vector<int>> buckets_;
    std::vector<std::vector<int>> neighbors_;

    static std::int64_t hashKey(int ix, int iy, int iz);
    static void cellCoord(const Vec3& p, double inv_cell, int& ix, int& iy, int& iz);
};

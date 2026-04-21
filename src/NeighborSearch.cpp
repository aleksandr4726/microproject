#include "NeighborSearch.h"
#include <cmath>


// хеш координат ячейки сетки для быстрого доступа к корзине
std::int64_t NeighborSearch::hashKey(int ix, int iy, int iz) {
    constexpr std::int64_t p1 = 73856093;
    constexpr std::int64_t p2 = 19349663;
    constexpr std::int64_t p3 = 83492791;
    return (static_cast<std::int64_t>(ix) * p1)
         ^ (static_cast<std::int64_t>(iy) * p2)
         ^ (static_cast<std::int64_t>(iz) * p3);
}

// перевод координаты частицы в индексы ячейки пространственной сетки
void NeighborSearch::cellCoord(const Vec3& p, double inv_cell, int& ix, int& iy, int& iz) {
    ix = static_cast<int>(std::floor(p.x * inv_cell));
    iy = static_cast<int>(std::floor(p.y * inv_cell));
    iz = static_cast<int>(std::floor(p.z * inv_cell));
}

// построение пространственных корзин и списков соседей для всех активных частиц
void NeighborSearch::build(const std::vector<Particle>& particles, double cell_size, double support_radius) {
    cell_size_ = cell_size;
    support_ = support_radius;
    const double inv_cell = 1.0 / cell_size_;
    // раскладываем частицы по ячейкам сетки
    buckets_.clear();
    buckets_.reserve(particles.size() * 2);

    for (int i = 0; i < static_cast<int>(particles.size()); ++i) {
        if (!particles[i].active) continue;
        int ix, iy, iz;
        cellCoord(particles[i].pos, inv_cell, ix, iy, iz);
        buckets_[hashKey(ix, iy, iz)].push_back(i);
    }

    // затем для каждой частицы собираем соседей из своей и соседних ячеек
    neighbors_.assign(particles.size(), {});
    const double r2max = support_ * support_;

    for (int i = 0; i < static_cast<int>(particles.size()); ++i) {
        if (!particles[i].active) continue;

        int ix, iy, iz;
        cellCoord(particles[i].pos, inv_cell, ix, iy, iz);

        auto& nei = neighbors_[i];
        nei.reserve(64);

        for (int dx = -1; dx <= 1; ++dx) {
            for (int dy = -1; dy <= 1; ++dy) {
                for (int dz = -1; dz <= 1; ++dz) {
                    auto it = buckets_.find(hashKey(ix + dx, iy + dy, iz + dz));
                    if (it == buckets_.end()) continue;
                    for (int j : it->second) {
                        if (j == i || !particles[j].active) continue;
                        Vec3 rij = particles[i].pos - particles[j].pos;
                        // оставляем только частицы внутри радиуса поддержки ядра
                        if (norm2(rij) <= r2max) nei.push_back(j);
                    }
                }
            }
        }
    }
}

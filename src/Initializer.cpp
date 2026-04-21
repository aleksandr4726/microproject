#include "Initializer.h"
#include <cmath>
#include <algorithm>

namespace {
constexpr double PI = 3.14159265358979323846;

// простой детерминированный хеш для генерации псевдослучайного смещения
static inline std::uint32_t hash32(std::uint32_t x) {
    x ^= x >> 16;
    x *= 0x7feb352dU;
    x ^= x >> 15;
    x *= 0x846ca68bU;
    x ^= x >> 16;
    return x;
}

// число в диапазоне [0, 1)
static inline double u01(std::uint32_t& s) {
    s = hash32(s);
    return (s & 0x00FFFFFFU) / double(0x01000000U);
}

// число в диапазоне [-1, 1)
static inline double symm11(std::uint32_t& s) {
    return 2.0 * u01(s) - 1.0;
}

// координата последовательности халтона для более равномерного заполнения объема
static double halton(int index, int base) {
    double f = 1.0;
    double r = 0.0;
    int i = index;
    while (i > 0) {
        f /= static_cast<double>(base);
        r += f * static_cast<double>(i % base);
        i /= base;
    }
    return r;
}

// начальная скорость всего тела по заданному углу входа
static inline Vec3 initialVelocity(const Config& cfg) {
    const double a = cfg.entry_angle_deg * PI / 180.0;
    return {cfg.velocity * std::cos(a), 0.0, -cfg.velocity * std::sin(a)};
}

// перевод начальной температуры в энтальпию относительно температуры плавления
static inline double enthalpyFromT(const Config& cfg, double T) {
    const double Tm = cfg.melting_temp;
    if (T <= Tm) return cfg.cp_solid * (T - Tm);
    return cfg.latent_heat + cfg.cp_liquid * (T - Tm);
}
}

// создание начального облака частиц снежка
std::vector<Particle> Initializer::createSnowball(const Config& cfg) {
    const double R = cfg.radius0;
    const double dx = cfg.spacing;

    std::vector<Particle> ps;
    ps.reserve(50000);

    const Vec3 v0 = initialVelocity(cfg);

    // инициализация одной частицы с начальными полями
    auto pushParticle = [&](const Vec3& p) {
        Particle pt;
        pt.pos = p;
        pt.ref_pos = p;
        pt.vel = v0;
        pt.acc = {0,0,0};
        pt.rho = cfg.rho0;
        pt.enthalpy = enthalpyFromT(cfg, cfg.initial_temp);
        pt.temperature = cfg.initial_temp;
        pt.liquid_fraction = 0.0;
        pt.surface = 0;
        pt.active = 1;
        pt.detached = 0;
        ps.push_back(pt);
    };

    // заполнение шара тремя способами: дрожащая сетка, fcc или квазислучайное радиальное распределение
    if (cfg.init_packing == InitPacking::JitteredGrid) {
        const int nx = static_cast<int>(std::ceil(2.0 * R / dx)) + 1;
        const double jitter = cfg.jitter_amp * dx;
        for (int ix = 0; ix < nx; ++ix) {
            const double x0 = -R + ix * dx;
            for (int iy = 0; iy < nx; ++iy) {
                const double y0 = -R + iy * dx;
                for (int iz = 0; iz < nx; ++iz) {
                    const double z0 = -R + iz * dx;
                    std::uint32_t s = cfg.init_seed;
                    s ^= static_cast<std::uint32_t>(ix * 73856093u);
                    s ^= static_cast<std::uint32_t>(iy * 19349663u);
                    s ^= static_cast<std::uint32_t>(iz * 83492791u);

                    const double x = x0 + jitter * symm11(s);
                    const double y = y0 + jitter * symm11(s);
                    const double z = z0 + jitter * symm11(s);

                    // берем только точки, попавшие внутрь шара
                    if (x*x + y*y + z*z <= R*R) pushParticle({x,y,z});
                }
            }
        }
    } else if (cfg.init_packing == InitPacking::FCC) {
        const double a = dx * std::sqrt(2.0);
        const int n = static_cast<int>(std::ceil(2.0 * R / a)) + 2;
        const Vec3 basis[4] = {
            {0,0,0},
            {0,0.5*a,0.5*a},
            {0.5*a,0,0.5*a},
            {0.5*a,0.5*a,0}
        };

        for (int i = -n; i <= n; ++i) {
            for (int j = -n; j <= n; ++j) {
                for (int k = -n; k <= n; ++k) {
                    Vec3 cell{i*a, j*a, k*a};
                    for (const auto& b : basis) {
                        Vec3 p{cell.x + b.x, cell.y + b.y, cell.z + b.z};
                        if (p.x*p.x + p.y*p.y + p.z*p.z <= R*R) pushParticle(p);
                    }
                }
            }
        }
    } else {
        const double volume = (4.0/3.0) * PI * R*R*R;
        const int Ntarget = std::max(1000, static_cast<int>(std::round(volume / (dx*dx*dx))));
        ps.reserve(Ntarget);
        int idx = 1;
        while (static_cast<int>(ps.size()) < Ntarget) {
            const double u1 = halton(idx, 2);
            const double u2 = halton(idx, 3);
            const double u3 = halton(idx, 5);
            ++idx;

            const double r = R * std::cbrt(u1);
            const double cz = 1.0 - 2.0 * u2;
            const double sz = std::sqrt(std::max(0.0, 1.0 - cz * cz));
            const double phi = 2.0 * PI * u3;

            pushParticle({r * sz * std::cos(phi), r * sz * std::sin(phi), r * cz});
        }
    }

    // одинаковая масса частицы из общей массы шара
    const double volume = (4.0/3.0) * PI * R*R*R;
    const double m = cfg.rho0 * volume / static_cast<double>(std::max<std::size_t>(1, ps.size()));
    for (auto& p : ps) p.mass = m;

    return ps;
}

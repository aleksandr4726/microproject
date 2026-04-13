#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>

namespace fs = std::filesystem;

static constexpr double PI = 3.14159265358979323846;


// Вектор 3D
struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    Vec3() = default;
    Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}

    Vec3 operator+(const Vec3& other) const {
        return {x + other.x, y + other.y, z + other.z};
    }

    Vec3 operator-(const Vec3& other) const {
        return {x - other.x, y - other.y, z - other.z};
    }

    Vec3 operator*(double a) const {
        return {x * a, y * a, z * a};
    }

    Vec3& operator+=(const Vec3& other) {
        x += other.x;
        y += other.y;
        z += other.z;
        return *this;
    }
};

static double norm(const Vec3& v) {
    return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}

// Параметры модели
struct Config {
    // Геометрия снежка
    double R0 = 1.10;           // начальный радиус, м
    double rho_ice = 917.0;     // плотность льда, кг/м^3

    // Начальные условия
    double z0 = 10000.0;        // начальная высота центра, м
    double v0 = 250.0;          // начальная скорость, м/с
    double entry_angle_deg = 30.0; // угол входа к горизонту, градусы

    // Физика
    double g = 9.81;            // ускорение свободного падения
    double Cd = 0.90;           // коэффициент сопротивления
    double eta = 1.00;          // всё аэродинамическое тепло идёт только на таяние
    double anisotropy = 0.65;
    double Lm = 3.34e5;         // удельная теплота плавления, Дж/кг

    // Атмосфера
    double rho0_air = 1.225;    // плотность воздуха на уровне моря
    double H = 8400.0;          // масштаб высоты атмосферы, м

    // Интегрирование
    double dt = 0.02;           // шаг по времени
    double tf = 320.0;          // максимальное время
    int output_every = 5;       // пишем кадр реже, чтобы не получить слишком много файлов

    // Облако точек
    double dx = 0.04;           // шаг заполнения объёма точками
    bool center_for_visualization = true; // держим снежок в центре сцены
};

// Состояние снежка
struct SnowballState {
    Vec3 pos;           // положение центра
    Vec3 vel;           // скорость центра
    double m = 0.0;     // масса
    double R = 0.0;     // эквивалентный радиус по массе

    // диагностические величины
    double rho_air = 0.0;
    double area = 0.0;
    double speed = 0.0;
    double heat_power = 0.0;
    double dm_dt = 0.0;
};

// Опорная точка облака
struct RefPoint {
    Vec3 r0;            // положение в начальном шаре относительно центра
    double r_rel;       // |r0| / R0
    double bury_depth;  // на сколько метров точка находится ниже начальной поверхности: R0 - |r0|
};

// Вспомогательные функции

static std::string zero_pad(int value, int width = 5) {
    std::ostringstream ss;
    ss << std::setw(width) << std::setfill('0') << value;
    return ss.str();
}

static double sphere_volume(double R) {
    return (4.0 / 3.0) * PI * R * R * R;
}

static double mass_from_radius(double R, double rho_ice) {
    return rho_ice * sphere_volume(R);
}

static double radius_from_mass(double m, double rho_ice) {
    if (m <= 0.0) return 0.0;
    return std::cbrt(3.0 * m / (4.0 * PI * rho_ice));
}

static double rho_air_at(double z, const Config& cfg) {
    const double z_clamped = std::max(0.0, z);
    return cfg.rho0_air * std::exp(-z_clamped / cfg.H);
}


// Генерация 3D-объёма точек
static std::vector<RefPoint> make_reference_cloud(double R0, double dx) {
    std::vector<RefPoint> pts;

    if (R0 <= 0.0 || dx <= 0.0) {
        return pts;
    }

    // Квазиравномерное заполнение объёма шара через последовательность Халтона.
    // Точки добавляются парами p и -p, чтобы начальное условие было центрально-симметричным.

    const double target_count_real = sphere_volume(R0) / (dx * dx * dx);
    int target_count = std::max(1, static_cast<int>(std::round(target_count_real)));

    // Центральная точка.
    pts.push_back({Vec3{0.0, 0.0, 0.0}, 0.0, R0});

    int n_pairs = std::max(1, (target_count - 1) / 2);
    pts.reserve(static_cast<std::size_t>(2 * n_pairs + 1));

    auto halton = [](int index, int base) {
        double f = 1.0;
        double r = 0.0;
        int i = index;
        while (i > 0) {
            f /= static_cast<double>(base);
            r += f * static_cast<double>(i % base);
            i /= base;
        }
        return r;
    };

    for (int i = 1; i <= n_pairs; ++i) {
        const double u1 = halton(i, 2);
        const double u2 = halton(i, 3);
        const double u3 = halton(i, 5);

        const double r = R0 * std::cbrt(u1);
        const double cos_theta = 2.0 * u2 - 1.0;
        const double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));
        const double phi = 2.0 * PI * u3;

        const double x = r * sin_theta * std::cos(phi);
        const double y = r * sin_theta * std::sin(phi);
        const double z = r * cos_theta;

        Vec3 p1{x, y, z};
        Vec3 p2{-x, -y, -z};

        const double r_rel = (R0 > 0.0) ? (r / R0) : 0.0;
        const double bury_depth = R0 - r;

        pts.push_back({p1, r_rel, bury_depth});
        pts.push_back({p2, r_rel, bury_depth});
    }

    return pts;
}

// Один шаг физики
static void step_snowball(
    SnowballState& s,
    const Config& cfg,
    const std::vector<RefPoint>& ref_cloud,
    std::vector<double>& melt_depth,
    double point_mass
) {
    s.rho_air = rho_air_at(s.pos.z, cfg);
    s.area = PI * s.R * s.R;
    s.speed = norm(s.vel);

    if (s.m <= 1e-9 || s.R <= 1e-9 || s.speed <= 1e-12) {
        s.m = std::max(s.m, 1e-9);
        s.R = radius_from_mass(s.m, cfg.rho_ice);
        s.heat_power = 0.0;
        s.dm_dt = 0.0;
        return;
    }

    // Направление набегающего потока.
    Vec3 vhat = s.vel * (1.0 / s.speed);

    // Полная аэродинамическая мощность, идущая на плавление.
    s.heat_power = 0.5 * s.rho_air * cfg.Cd * s.area * s.speed * s.speed * s.speed;
    s.dm_dt = -s.heat_power / cfg.Lm;

    // Более мягкая и правдоподобная модель распределения теплового потока по поверхности.
    //
    // q(mu) ~ q_back + (1 - q_back) * mu^p,   mu = max(cos(theta), 0)
    //
    // q_back > 0 даёт небольшой подвод тепла и вне чистой лобовой точки,
    // p управляет тем, насколько сильно выделяется носовая часть.
    const double p = 1.0;
    const double q_back = 0.12;
    // q_avg — средний поток по всей поверхности, если бы тепло распределялось равномерно.
    const double q_avg = (s.area > 1e-12) ? (s.heat_power / (4.0 * s.area)) : 0.0;
    const double mean_shape = q_back + (1.0 - q_back) / (p + 1.0);

    for (std::size_t i = 0; i < ref_cloud.size(); ++i) {
        if (melt_depth[i] >= ref_cloud[i].bury_depth) {
            continue;
        }

        const RefPoint& rp = ref_cloud[i];
        const double rnorm = std::sqrt(
            rp.r0.x * rp.r0.x +
            rp.r0.y * rp.r0.y +
            rp.r0.z * rp.r0.z
        );

        double mu = 0.0;
        if (rnorm > 1e-12) {
            mu = (rp.r0.x * vhat.x + rp.r0.y * vhat.y + rp.r0.z * vhat.z) / rnorm;
            mu = std::max(0.0, mu);
        }

        const double shape = q_back + (1.0 - q_back) * std::pow(mu, p);
        const double q_local = (mean_shape > 1e-12) ? (q_avg * shape / mean_shape) : 0.0; // Вт/м^2
        const double melt_speed = q_local / (cfg.rho_ice * cfg.Lm); // м/с

        melt_depth[i] += melt_speed * cfg.dt;
    }

    // Масса определяется числом ещё не расплавившихся точек
    std::size_t alive_count = 0;
    for (std::size_t i = 0; i < ref_cloud.size(); ++i) {
        if (melt_depth[i] < ref_cloud[i].bury_depth) {
            ++alive_count;
        }
    }

    s.m = std::max(point_mass * static_cast<double>(alive_count), 1e-9);
    s.R = radius_from_mass(s.m, cfg.rho_ice);

    // Центр движется равномерно с постоянной скоростью.
    s.pos += s.vel * cfg.dt;
}


// VTU

static void write_vtu_cloud(
    const fs::path& filename,
    const std::vector<RefPoint>& ref_cloud,
    const std::vector<double>& melt_depth,
    const SnowballState& s,
    const Config& cfg,
    double R0
) {
    Vec3 vhat{0.0, 0.0, -1.0};
    const double spd = norm(s.vel);
    if (spd > 1e-12) {
        vhat = s.vel * (1.0 / spd);
    }

    std::vector<std::size_t> alive;
    alive.reserve(ref_cloud.size());
    for (std::size_t i = 0; i < ref_cloud.size(); ++i) {
        if (melt_depth[i] < ref_cloud[i].bury_depth) {
            alive.push_back(i);
        }
    }

    const std::size_t n = std::max<std::size_t>(1, alive.size());

    std::ofstream out(filename);
    if (!out) {
        throw std::runtime_error("Не удалось открыть файл для записи: " + filename.string());
    }

    out << "<?xml version=\"1.0\"?>\n";
    out << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    out << "  <UnstructuredGrid>\n";
    out << "    <Piece NumberOfPoints=\"" << n << "\" NumberOfCells=\"" << n << "\">\n";

    out << "      <PointData Scalars=\"r_rel\">\n";

    auto write_scalar_array = [&](const std::string& name, auto generator) {
        out << "        <DataArray type=\"Float64\" Name=\"" << name
            << "\" NumberOfComponents=\"1\" format=\"ascii\">\n          ";
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t idx = alive.empty() ? 0 : alive[i];
            out << generator(idx);
            if (i + 1 != n) out << ' ';
        }
        out << "\n        </DataArray>\n";
    };

    write_scalar_array("r_rel", [&](std::size_t idx) {
        return ref_cloud[idx].r_rel;
    });

    write_scalar_array("R_equiv", [&](std::size_t) {
        return s.R;
    });

    write_scalar_array("m_total", [&](std::size_t) {
        return s.m;
    });

    write_scalar_array("rho_air", [&](std::size_t) {
        return s.rho_air;
    });

    write_scalar_array("speed", [&](std::size_t) {
        return s.speed;
    });

    write_scalar_array("heat_power", [&](std::size_t) {
        return s.heat_power;
    });

    write_scalar_array("dm_dt", [&](std::size_t) {
        return s.dm_dt;
    });

    write_scalar_array("z_center", [&](std::size_t) {
        return s.pos.z;
    });

    write_scalar_array("melt_depth", [&](std::size_t idx) {
        return melt_depth[idx];
    });

    write_scalar_array("front_bias", [&](std::size_t idx) {
        const RefPoint& rp = ref_cloud[idx];
        const double rnorm = std::sqrt(
            rp.r0.x * rp.r0.x +
            rp.r0.y * rp.r0.y +
            rp.r0.z * rp.r0.z
        );
        if (rnorm <= 1e-12) return 0.0;
        const double val = (rp.r0.x * vhat.x + rp.r0.y * vhat.y + rp.r0.z * vhat.z) / rnorm;
        return std::max(0.0, val);
    });

    out << "      </PointData>\n";

    out << "      <Points>\n";
    out << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    out << "          ";
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t idx = alive.empty() ? 0 : alive[i];
        Vec3 p = ref_cloud[idx].r0;

        if (!cfg.center_for_visualization) {
            p += s.pos;
        }

        out << p.x << ' ' << p.y << ' ' << p.z;
        if (i + 1 != n) out << ' ';
    }
    out << "\n";
    out << "        </DataArray>\n";
    out << "      </Points>\n";

    out << "      <Cells>\n";

    out << "        <DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n          ";
    for (std::size_t i = 0; i < n; ++i) {
        out << static_cast<int>(i);
        if (i + 1 != n) out << ' ';
    }
    out << "\n        </DataArray>\n";

    out << "        <DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n          ";
    for (std::size_t i = 0; i < n; ++i) {
        out << static_cast<int>(i + 1);
        if (i + 1 != n) out << ' ';
    }
    out << "\n        </DataArray>\n";

    out << "        <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n          ";
    for (std::size_t i = 0; i < n; ++i) {
        out << 1;
        if (i + 1 != n) out << ' ';
    }
    out << "\n        </DataArray>\n";

    out << "      </Cells>\n";

    out << "    </Piece>\n";
    out << "  </UnstructuredGrid>\n";
    out << "</VTKFile>\n";
}

// PVD
static void write_pvd(
    const fs::path& filename,
    const std::vector<std::pair<double, std::string>>& entries
) {
    std::ofstream out(filename);
    if (!out) {
        throw std::runtime_error("Не удалось открыть PVD для записи: " + filename.string());
    }

    out << "<?xml version=\"1.0\"?>\n";
    out << "<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    out << "  <Collection>\n";
    for (const auto& e : entries) {
        out << "    <DataSet timestep=\"" << e.first
            << "\" group=\"\" part=\"0\" file=\"" << e.second << "\"/>\n";
    }
    out << "  </Collection>\n";
    out << "</VTKFile>\n";
}


int main() {
    try {
        Config cfg;

        const fs::path out_dir = "snowball_output";
        fs::create_directories(out_dir);

        SnowballState s;
        s.R = cfg.R0;
        s.m = mass_from_radius(cfg.R0, cfg.rho_ice);
        s.pos = {0.0, 0.0, cfg.z0};

        const double ang = cfg.entry_angle_deg * PI / 180.0;
        s.vel = {
            cfg.v0 * std::cos(ang),
            0.0,
            -cfg.v0 * std::sin(ang)
        };

        // Диагностика до первого кадра
        s.rho_air = rho_air_at(s.pos.z, cfg);
        s.area = PI * s.R * s.R;
        s.speed = norm(s.vel);
        s.heat_power = 0.5 * s.rho_air * cfg.Cd * s.area * s.speed * s.speed * s.speed;
        s.dm_dt = -s.heat_power / cfg.Lm;

        const auto ref_cloud = make_reference_cloud(cfg.R0, cfg.dx);
        std::vector<double> melt_depth(ref_cloud.size(), 0.0);
        const double point_mass = s.m / static_cast<double>(ref_cloud.size());

        std::cout << "Создано точек облака: " << ref_cloud.size() << "\n";
        std::cout << "Текущая плотность сетки dx = " << cfg.dx << " м\n";
        std::cout << "Шаг по времени dt = " << cfg.dt << " c\n";
        std::cout << "Кадр пишется каждые " << cfg.output_every << " шага(ов)\n";
        std::cout << "Начальная масса снежка: " << s.m << " кг\n";

        std::vector<std::pair<double, std::string>> pvd_entries;

        const int nsteps = static_cast<int>(std::ceil(cfg.tf / cfg.dt));
        int frame_id = 0;

        for (int step = 0; step <= nsteps; ++step) {
            const double t = step * cfg.dt;

            if (step % cfg.output_every == 0) {
                const std::string name = "snowball_" + zero_pad(frame_id, 5) + ".vtu";
                const fs::path fname = out_dir / name;

                write_vtu_cloud(fname, ref_cloud, melt_depth, s, cfg, cfg.R0);
                pvd_entries.push_back({t, name});
                ++frame_id;
            }

            if (s.pos.z <= s.R || s.m <= 1e-6 || s.R <= 1e-6) {
                std::cout << "Симуляция остановлена на t = " << t
                          << " c, z = " << s.pos.z
                          << " м, R = " << s.R
                          << " м, m = " << s.m << " кг\n";
                break;
            }

            step_snowball(s, cfg, ref_cloud, melt_depth, point_mass);
        }

        write_pvd(out_dir / "snowball.pvd", pvd_entries);
        return 0;
    }
    catch (const std::exception& e) {
        std::cerr << "Ошибка: " << e.what() << "\n";
        return 1;
    }
}
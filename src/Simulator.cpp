#include "Simulator.h"
#include "Initializer.h"
#include "VTUWriter.h"

#include <cmath>
#include <iostream>
#include <algorithm>

namespace {
constexpr double PI = 3.14159265358979323846;

// гармоническое среднее для коэффициентов переноса между двумя частицами
static inline double harmonicMean(double a, double b) {
    return (2.0 * a * b) / (a + b + 1e-12);
}

// восстановление вектора скорости тела по модулю и углу входа
static inline Vec3 bodyVelocityFromConfig(const Config& cfg) {
    const double a = cfg.entry_angle_deg * PI / 180.0;
    return {cfg.velocity * std::cos(a), 0.0, -cfg.velocity * std::sin(a)};
}

// направление набегающего потока в системе тела
static inline Vec3 incomingFlowDirection(const Config& cfg) {
    // Направление набегающего потока в системе тела:
    // противоположно направлению движения тела.
    const Vec3 v = bodyVelocityFromConfig(cfg);
    return normalized(v * (-1.0));
}
}
// создание симулятора и начального облака частиц
Simulator::Simulator(const Config& cfg)
    : cfg_(cfg), kernel_(cfg_.h_factor * cfg_.spacing) {
    particles_ = Initializer::createSnowball(cfg_);
}

// основной цикл по времени с периодической записью кадров
void Simulator::run() {
    std::cout << "Particles: " << particles_.size() << "\n";
    writeFrame();

    const int nsteps = static_cast<int>(std::ceil(cfg_.tf / cfg_.dt));
    for (int s = 0; s < nsteps; ++s) {
        stepOnce();
        time_ += cfg_.dt;
        ++step_;

        if (step_ % cfg_.output_every == 0) {
            int alive = 0;
            int surface_cnt = 0;
            double max_lf = 0.0;

            for (const auto& p : particles_) {
                if (!p.active) continue;
                ++alive;
                if (p.surface) ++surface_cnt;
                max_lf = std::max(max_lf, p.liquid_fraction);
            }

            std::cout << "step=" << step_
                      << " alive=" << alive
                      << " surface=" << surface_cnt
                      << " max_lf=" << max_lf
                      << "\n";

            writeFrame();
        }
    }
}

// один шаг: обновление состояний, sph-механика, сглаживание поверхности и нагрев
void Simulator::stepOnce() {
    for (auto& p : particles_) {
        if (!p.active) continue;
        enthalpyToState(p);
        updateMaterialProps(p);
    }

    const double support = kernel_.supportRadius();
    nsearch_.build(particles_, support, support);

    markSurface();
    computeDensity();
    computePressure();

    std::vector<Vec3> dv_xsph(particles_.size(), Vec3{0.0, 0.0, 0.0});
    computeForces(dv_xsph);
    integrate(dv_xsph);
    smoothSurfaceLayer();

    updateEnthalpy();
}

// перевод энтальпии частицы в температуру и долю жидкой фазы
void Simulator::enthalpyToState(Particle& p) const {
    const double Tm = cfg_.melting_temp;
    const double L = cfg_.latent_heat;

    if (p.enthalpy <= 0.0) {
        p.liquid_fraction = 0.0;
        p.temperature = Tm + p.enthalpy / cfg_.cp_solid;
    } else if (p.enthalpy < L) {
        p.liquid_fraction = std::clamp(p.enthalpy / L, 0.0, 1.0);
        p.temperature = Tm;
    } else {
        p.liquid_fraction = 1.0;
        p.temperature = Tm + (p.enthalpy - L) / cfg_.cp_liquid;
    }
}

// эффективные свойства частицы как смеси твердой и жидкой фаз
void Simulator::updateMaterialProps(Particle& p) const {
    const double f = std::clamp(p.liquid_fraction, 0.0, 1.0);
    p.nu = (1.0 - f) * cfg_.nu_solid + f * cfg_.nu_liquid;
    p.mu = p.nu * std::max(1e-12, (p.rho > 0.0 ? p.rho : cfg_.rho0));
    p.k  = (1.0 - f) * cfg_.k_solid + f * cfg_.k_liquid;
}

// выделение поверхностных частиц по соседям и геометрии
void Simulator::markSurface() {
    // Комбинированный критерий поверхности:
    // 1) дефицит соседей
    // 2) близость к внешнему радиусу тела
    // 3) анизотропия направлений на соседей
    constexpr double ANISO_THR = 0.18;

    const Vec3 com = computeCenterOfMass();
    double rmax = 0.0;
    for (const auto& p : particles_) {
        if (!p.active) continue;
        rmax = std::max(rmax, norm(p.pos - com));
    }

    for (int i = 0; i < static_cast<int>(particles_.size()); ++i) {
        auto& pi = particles_[i];
        if (!pi.active) {
            pi.surface = 0;
            continue;
        }

        const auto& nei = nsearch_.neighbors(i);
        Vec3 sum_dir{0.0, 0.0, 0.0};
        int cnt = 0;

        for (int j : nei) {
            if (!particles_[j].active) continue;
            Vec3 rij = pi.pos - particles_[j].pos;
            const double r2 = norm2(rij);
            if (r2 <= 1e-18) continue;
            sum_dir += rij / std::sqrt(r2);
            ++cnt;
        }

        const double aniso = (cnt > 0) ? norm(sum_dir) / static_cast<double>(cnt) : 1.0;
        const double r = norm(pi.pos - com);

        const bool by_count  = (cnt < cfg_.surface_neighbor_threshold);
        const bool by_radius = (r > 0.94 * rmax);
        const bool by_aniso  = (aniso > ANISO_THR);

        pi.surface = (by_count || by_radius || by_aniso) ? 1 : 0;
    }
}

// плотность частицы через сумму вкладов соседей по ядру
void Simulator::computeDensity() {
    for (int i = 0; i < static_cast<int>(particles_.size()); ++i) {
        auto& pi = particles_[i];
        if (!pi.active) continue;

        double rho = pi.mass * kernel_.W(0.0);

        for (int j : nsearch_.neighbors(i)) {
            const auto& pj = particles_[j];
            if (!pj.active) continue;
            rho += pj.mass * kernel_.W(norm(pi.pos - pj.pos));
        }

        pi.rho = std::max(1e-9, rho);
    }
}

// давление из уравнения состояния по локальной плотности
void Simulator::computePressure() {
    const double B = cfg_.rho0 * cfg_.c0 * cfg_.c0 / cfg_.gamma;

    for (auto& p : particles_) {
        if (!p.active) continue;

        const double q = p.rho / cfg_.rho0;
        p.pressure = B * (std::pow(q, cfg_.gamma) - 1.0);
    }
}

// соседские sph-силы давления и заготовка под xsph-сглаживание скоростей
void Simulator::computeForces(std::vector<Vec3>& dv_xsph) {
    // Упрощённая SPH-механика: давление + XSPH-заготовка.
    for (auto& p : particles_) {
        if (!p.active) continue;
        p.acc = {0.0, 0.0, 0.0};
    }

    for (int i = 0; i < static_cast<int>(particles_.size()); ++i) {
        auto& pi = particles_[i];
        if (!pi.active) continue;

        for (int j : nsearch_.neighbors(i)) {
            const auto& pj = particles_[j];
            if (!pj.active) continue;

            const Vec3 rij = pi.pos - pj.pos;
            const double r = norm(rij);
            if (r < 1e-12) continue;

            const Vec3 gradW = kernel_.gradW(rij);

            const double term =
                pi.pressure / (pi.rho * pi.rho) +
                pj.pressure / (pj.rho * pj.rho);

            pi.acc += gradW * (-pj.mass * term);

            // Если позже захочешь вернуть полноценный XSPH, заполнять нужно здесь.
            (void)dv_xsph;
        }
    }
}

// обновление скоростей и позиций с мягким ограничением подвижности твердой фазы
void Simulator::integrate(const std::vector<Vec3>& dv_xsph) {

    const Vec3 com = computeCenterOfMass();

    for (int i = 0; i < static_cast<int>(particles_.size()); ++i) {
        auto& p = particles_[i];
        if (!p.active) continue;

        const double liquid = std::clamp(p.liquid_fraction, 0.0, 1.0);
        // чем больше расплавлена частица, тем свободнее она движется
        const double mobility = 0.15 + 0.85 * liquid * liquid;
        p.vel += p.acc * (cfg_.dt * mobility);
        if (cfg_.use_xsph) {
            const double eps =
                ((1.0 - liquid) * cfg_.xsph_eps_solid + liquid * cfg_.xsph_eps_liquid) * mobility;
            p.vel += dv_xsph[i] * eps;
        }
        const double damp = std::exp(-(7.0 * (1.0 - liquid) + 1.2 * liquid) * cfg_.dt);
        p.vel *= damp;
        p.pos += p.vel * cfg_.dt;

        // слабая память исходной формы для еще почти твердого ядра
        if (liquid < 0.25) {
            const double blend = std::clamp((0.25 - liquid) / 0.25, 0.0, 1.0);
            const Vec3 target = com + p.ref_pos;
            p.pos += (target - p.pos) * (0.10 * blend);
            p.vel *= (1.0 - 0.20 * blend);
        }
    }
}

// мягкое сглаживание только внешнего слоя после шага движения
void Simulator::smoothSurfaceLayer() {
    // Очень мягкое сглаживание только внешнего слоя.
    // Убираем зубчатость и локальные выбросы поверхности,
    // но не даём оболочке заметно схлопываться к центру.
    const Vec3 com = computeCenterOfMass();

    std::vector<Vec3> new_pos(particles_.size());
    for (int i = 0; i < static_cast<int>(particles_.size()); ++i) {
        new_pos[i] = particles_[i].pos;
    }

    for (int i = 0; i < static_cast<int>(particles_.size()); ++i) {
        auto& pi = particles_[i];
        if (!pi.active) continue;
        if (!pi.surface) continue;
        if (pi.liquid_fraction < 0.05) continue;

        Vec3 avg{0.0, 0.0, 0.0};
        double wsum = 0.0;

        for (int j : nsearch_.neighbors(i)) {
            const auto& pj = particles_[j];
            if (!pj.active) continue;

            const double r = norm(pi.pos - pj.pos);
            const double w = kernel_.W(r);
            avg += pj.pos * w;
            wsum += w;
        }

        if (wsum <= 1e-12) continue;
        avg /= wsum;

        Vec3 candidate = pi.pos + 0.06 * (avg - pi.pos);

        const Vec3 rel_old = pi.pos - com;
        const Vec3 rel_new = candidate - com;
        const double r_old = norm(rel_old);
        const double r_new = norm(rel_new);
        if (r_old > 1e-12 && r_new > 1e-12) {
            candidate = com + rel_new * (r_old / r_new);
        }

        new_pos[i] = candidate;
    }

    for (int i = 0; i < static_cast<int>(particles_.size()); ++i) {
        auto& p = particles_[i];
        if (!p.active) continue;
        if (!p.surface) continue;
        if (p.liquid_fraction < 0.05) continue;

        p.vel *= 0.92;
        p.pos = new_pos[i];
    }
}

// теплоперенос между частицами и внешний нагрев с последующей потерей массы
void Simulator::updateEnthalpy() {
    const int N = static_cast<int>(particles_.size());
    std::vector<double> dhdt(N, 0.0);
    std::vector<double> dm(N, 0.0);

    const double m_ref =
        cfg_.rho0 * (4.0 / 3.0) * PI * cfg_.radius0 * cfg_.radius0 * cfg_.radius0
        / std::max(1, static_cast<int>(particles_.size()));

    const double h = kernel_.h;
    const double eps2 = cfg_.delta_eps_h2 * h * h;
    const Vec3 com = computeCenterOfMass();
    const Vec3 flow_dir = incomingFlowDirection(cfg_);

    // Внутренняя теплопроводность между частицами.
    // сначала считаем внутренний перенос тепла по соседям
    for (int i = 0; i < N; ++i) {
        const auto& pi = particles_[i];
        if (!pi.active) continue;

        for (int j : nsearch_.neighbors(i)) {
            const auto& pj = particles_[j];
            if (!pj.active) continue;

            const Vec3 rij = pi.pos - pj.pos;
            const double r2 = norm2(rij);
            if (r2 <= 1e-18) continue;

            const Vec3 gradW = kernel_.gradW(rij);
            const double rdotg = dot(rij, gradW);
            const double kij = harmonicMean(pi.k, pj.k);
            const double factor =
                2.0 * kij * pj.mass * rdotg / ((r2 + eps2) * pi.rho * pj.rho);

            dhdt[i] += factor * (pj.temperature - pi.temperature);
        }
    }

    // затем добавляем внешний неравномерный нагрев поверхности
    if (cfg_.total_heat_power != 0.0) {
        std::vector<double> weights(N, 0.0);
        double wsum = 0.0;

        double rmax = 0.0;
        for (const auto& p : particles_) {
            if (!p.active) continue;
            rmax = std::max(rmax, norm(p.pos - com));
        }

        for (int i = 0; i < N; ++i) {
            const auto& p = particles_[i];
            if (!p.active) continue;
            if (cfg_.heat_on_surface && !p.surface) continue;

            const Vec3 rel = p.pos - com;
            const Vec3 normal = normalized(rel);

            // Максимум там, где нормаль смотрит навстречу потоку.
            const double mu_front = std::max(0.0, dot(normal, flow_dir));

            // Лоб греется сильнее, тыл не обнуляется.
            const double angular =
                cfg_.q_back + (1.0 - cfg_.q_back) * std::pow(mu_front, cfg_.front_power);

            // Внешний слой получает больше тепла, но без слишком агрессивного усиления.
            const double radial = norm(rel);
            const double exposed =
                std::clamp((radial - 0.85 * rmax) / std::max(1e-12, 0.15 * rmax), 0.0, 1.0);

            weights[i] = angular * (0.70 + 0.30 * exposed);
            wsum += weights[i];
        }

        if (wsum > 0.0) {
            for (int i = 0; i < N; ++i) {
                auto& p = particles_[i];
                if (!p.active || weights[i] <= 0.0) continue;

                const double P_i = cfg_.total_heat_power * weights[i] / wsum;

                if (p.enthalpy < 0.0) {
                    // До Tm тепло в основном идёт в нагрев.
                    dhdt[i] += 0.90 * P_i / std::max(1e-12, p.mass);
                    dm[i]   += 0.10 * P_i * cfg_.dt / std::max(1e-12, cfg_.latent_heat);
                } else {
                    // После выхода на плавление — умеренная абляция.
                    dhdt[i] += 0.10 * P_i / std::max(1e-12, p.mass);
                    dm[i]   += 0.90 * P_i * cfg_.dt / std::max(1e-12, cfg_.latent_heat);
                }
            }
        }
    }

    for (int i = 0; i < N; ++i) {
        auto& p = particles_[i];
        if (!p.active) continue;

        p.enthalpy += cfg_.dt * dhdt[i];
        enthalpyToState(p);

        // поверхностная частица теряет массу и при сильной абляции удаляется
        if (p.surface && dm[i] > 0.0) {
            p.mass = std::max(0.0, p.mass - 4.0 * dm[i]);

            // Средний порог удаления: не почти сразу, но и не ждать почти нулевой массы.
            if (p.mass < 0.70 * m_ref || (p.liquid_fraction > 0.45 && p.mass < 0.82 * m_ref)) {
                p.active = 0;
                continue;
            }
        }
    }
}

// центр масс нужен для памяти формы и для центрирования тела при выводе
Vec3 Simulator::computeCenterOfMass() const {
    double M = 0.0;
    Vec3 c{0.0, 0.0, 0.0};

    for (const auto& p : particles_) {
        if (!p.active) continue;
        M += p.mass;
        c += p.pos * p.mass;
    }

    if (M > 0.0) c /= M;
    return c;
}

// запись текущего состояния в vtu с центрированием по центру масс
void Simulator::writeFrame() {
    const Vec3 com = computeCenterOfMass();
    std::vector<Particle> out = particles_;

    for (auto& p : out) {
        if (p.active) {
            p.pos -= com;
        }
    }

    VTUWriter::writeFrame(
        cfg_.output_dir,
        frame_,
        out,
        com.z,
        cfg_.total_heat_power
    );

    ++frame_;
}
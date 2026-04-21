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
            for (const auto& p : particles_)
                if (p.active) ++alive;

            std::cout << "step=" << step_
                      << " alive=" << alive << "\n";

            writeFrame();
        }
    }
}
// один шаг: обновление состояний, sph-механика и нагрев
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

    std::vector<Vec3> dv_xsph(particles_.size(), Vec3{0,0,0});
    computeForces(dv_xsph);
    integrate(dv_xsph);

    updateEnthalpy();
}
// перевод энтальпии частицы в температуру и долю жидкой фазы
void Simulator::enthalpyToState(Particle& p) const {
    const double Tm = cfg_.melting_temp;
    const double L = cfg_.latent_heat;

    if (p.enthalpy <= 0.0) {
        p.liquid_fraction = 0.0;
        p.temperature = Tm + p.enthalpy / cfg_.cp_solid;
    }
    else if (p.enthalpy < L) {
        p.liquid_fraction = std::clamp(p.enthalpy / L, 0.0, 1.0);
        p.temperature = Tm;
    }
    else {
        p.liquid_fraction = 1.0;
        p.temperature = Tm + (p.enthalpy - L) / cfg_.cp_liquid;
    }
}
// эффективные свойства частицы как смеси твердой и жидкой фаз
void Simulator::updateMaterialProps(Particle& p) const {
    const double f = p.liquid_fraction;
    p.nu = (1.0 - f) * cfg_.nu_solid + f * cfg_.nu_liquid;
    p.mu = p.nu * std::max(1e-12, p.rho > 0.0 ? p.rho : cfg_.rho0);
    p.k  = (1.0 - f) * cfg_.k_solid + f * cfg_.k_liquid;
}
// выделение поверхностных частиц по числу соседей
void Simulator::markSurface() {
    for (int i = 0; i < static_cast<int>(particles_.size()); ++i) {
        auto& p = particles_[i];
        if (!p.active) {
            p.surface = 0;
            continue;
        }

        const auto& nei = nsearch_.neighbors(i);
        p.surface = (static_cast<int>(nei.size()) < 55) ? 1 : 0;
    }
}
// плотность частицы через сумму вкладов соседей по ядру
void Simulator::computeDensity() {

    for (int i = 0; i < particles_.size(); ++i) {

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

        double q = p.rho / cfg_.rho0;
        p.pressure = B * (std::pow(q, cfg_.gamma) - 1.0);
    }
}
// соседские sph-силы давления
void Simulator::computeForces(std::vector<Vec3>& dv_xsph) {

    for (auto& p : particles_) {
        if (!p.active) continue;
        p.acc = {0,0,0};
    }

    for (int i = 0; i < particles_.size(); ++i) {

        auto& pi = particles_[i];
        if (!pi.active) continue;

        for (int j : nsearch_.neighbors(i)) {

            const auto& pj = particles_[j];
            if (!pj.active) continue;

            Vec3 rij = pi.pos - pj.pos;
            double r = norm(rij);
            if (r < 1e-12) continue;

            Vec3 gradW = kernel_.gradW(rij);

            double term =
                pi.pressure / (pi.rho * pi.rho) +
                pj.pressure / (pj.rho * pj.rho);

            pi.acc += gradW * (-pj.mass * term);
        }
    }
}
// свободное обновление скоростей и позиций без памяти формы
void Simulator::integrate(const std::vector<Vec3>&) {

    for (auto& p : particles_) {

        if (!p.active) continue;

        p.vel += p.acc * cfg_.dt;
        p.pos += p.vel * cfg_.dt;
    }
}
// внешний нагрев поверхности и потеря массы частиц
void Simulator::updateEnthalpy() {

    const int N = particles_.size();
    std::vector<double> dm(N, 0.0);

    const double m_ref =
        cfg_.rho0 *
        (4.0/3.0) * PI *
        cfg_.radius0*cfg_.radius0*cfg_.radius0
        / particles_.size();

    // центр масс нужен для оценки внешней нормали поверхности
    Vec3 com = computeCenterOfMass();

    for (int i = 0; i < N; ++i) {

        auto& p = particles_[i];
        if (!p.active) continue;
        if (!p.surface) continue;

        Vec3 normal = normalized(p.pos - com);
        Vec3 flow_dir = normalized(Vec3{1,0,0});

        // чем сильнее частица смотрит навстречу потоку, тем больше ее нагрев
        double mu = std::max(0.0, dot(normal, flow_dir));
        double weight = std::pow(mu, 2.0);

        double P = cfg_.total_heat_power * weight / N;

        dm[i] = P * cfg_.dt / cfg_.latent_heat;
    }

    for (int i = 0; i < N; ++i) {

        auto& p = particles_[i];
        if (!p.active) continue;

        // поверхностная частица теряет массу и при сильной абляции удаляется
        if (dm[i] > 0.0) {
            p.mass -= dm[i];

            // Удаляем не почти сразу, а только после заметной потери массы.
            // 0.95 означает, что частица должна потерять около 5% исходной массы.
            if (p.mass < 0.999 * m_ref) {
                p.active = 0;
            }
        }
    }
}
// центр масс нужен для внешней нормали и для центрирования тела при выводе
Vec3 Simulator::computeCenterOfMass() const {

    double M = 0.0;
    Vec3 c{0,0,0};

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

    Vec3 com = computeCenterOfMass();

    std::vector<Particle> out = particles_;

    for (auto& p : out)
        if (p.active)
            p.pos -= com;

    VTUWriter::writeFrame(
        cfg_.output_dir,
        frame_,
        out,
        com.z,
        cfg_.total_heat_power
    );

    ++frame_;
}
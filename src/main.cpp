#include "Simulator.h"
#include <exception>
#include <iostream>

int main() {
    try {
        Config cfg;

        cfg.radius0 = 0.45;                  // начальный радиус снежка
        cfg.spacing = 0.03;                  // шаг между начальными частицами
        cfg.h_factor = 1.3;                  // коэффициент для радиуса сглаживания ядра

        cfg.dt = 2.0e-4;                     // шаг по времени
        cfg.tf = 5;                          // общее время моделирования
        cfg.output_every = 100;              // как часто писать кадр в vtu

        cfg.velocity = 5.0;                  // начальная скорость тела
        cfg.entry_angle_deg = 30.0;          // угол входа траектории в градусах
        cfg.center_for_visualization = true; // центрировать тело в кадре при выводе
        cfg.output_dir = "output_sph_full"; // папка для файлов результата

        cfg.total_heat_power = 10000050.0;   // суммарная мощность внешнего нагрева
        cfg.init_packing = InitPacking::FCC; // способ начальной упаковки частиц

        cfg.c0 = 25.0;                       // численная скорость звука для eos
        cfg.alpha_art_visc = 0.12;           // коэффициент искусственной вязкости
        cfg.delta_sph = 0.12;                // параметр дополнительной sp h-стабилизации
        cfg.nu_solid = 2.0e-3;               // кинематическая вязкость твердой фазы
        cfg.xsph_eps_solid = 0.35;           // сглаживание скоростей для твердой фазы
        cfg.surface_neighbor_threshold = 30; // порог соседей для выделения поверхности

        Simulator sim(cfg);
        sim.run();
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Fatal error: " << e.what() << '\n';
        return 1;
    }
}

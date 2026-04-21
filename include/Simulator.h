#pragma once
#include <vector>
#include "Config.h"
#include "Particle.h"
#include "Kernel.h"
#include "NeighborSearch.h"

class Simulator {
public:
    explicit Simulator(const Config& cfg);
    void run();

private:
    Config cfg_;
    std::vector<Particle> particles_;
    CubicSplineKernel3D kernel_;
    NeighborSearch nsearch_;

    double time_ = 0.0;
    int step_ = 0;
    int frame_ = 0;

    void stepOnce();

    void enthalpyToState(Particle& p) const;
    void updateMaterialProps(Particle& p) const;

    void markSurface();
    void computeDensity();
    void computePressure();
    void computeForces(std::vector<Vec3>& dv_xsph);
    void integrate(const std::vector<Vec3>& dv_xsph);
    void smoothSurfaceLayer();
    void applyGround();

    void updateEnthalpy();
    Vec3 computeCenterOfMass() const;
    void writeFrame();
};

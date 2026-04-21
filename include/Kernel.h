#pragma once
#include <cmath>
#include "Vec3.h"

struct CubicSplineKernel3D {
    double h = 1.0;
    double inv_h = 1.0;
    double inv_h3 = 1.0;
    double sigma = 1.0;

    static constexpr double PI = 3.14159265358979323846;

    explicit CubicSplineKernel3D(double smoothing_length = 1.0) {
        setH(smoothing_length);
    }

    void setH(double smoothing_length) {
        h = smoothing_length;
        inv_h = 1.0 / h;
        inv_h3 = inv_h * inv_h * inv_h;
        sigma = (1.0 / PI) * inv_h3;
    }

    double supportRadius() const { return 2.0 * h; }

    double W(double r) const {
        const double q = r * inv_h;
        if (q >= 2.0) return 0.0;
        if (q < 1.0) return sigma * (1.0 - 1.5 * q * q + 0.75 * q * q * q);
        const double t = 2.0 - q;
        return sigma * 0.25 * t * t * t;
    }

    Vec3 gradW(const Vec3& rvec) const {
        const double r = norm(rvec);
        if (r <= 1e-14) return {0,0,0};
        const double q = r * inv_h;
        if (q >= 2.0) return {0,0,0};

        double dW_dq = 0.0;
        if (q < 1.0) dW_dq = sigma * (-3.0 * q + 2.25 * q * q);
        else {
            const double t = 2.0 - q;
            dW_dq = sigma * (-0.75 * t * t);
        }

        const double coeff = (dW_dq * inv_h) / r;
        return {rvec.x * coeff, rvec.y * coeff, rvec.z * coeff};
    }
};

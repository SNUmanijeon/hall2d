#pragma once
#include "poisson.hpp"
#include <algorithm>
#include <cmath>
#include <string>
#include <utility>

// Units: n0, dx, v0=sqrt(e * 1 V / me), dx/v0, V, eV.
// State: n, n u, n v and (for adiabatic electrons) total energy density.
namespace hall {
constexpr double e = 1.602176634e-19, me = 9.1093837e-31, eps0 = 8.8541878128e-12;
constexpr double mi = 39.948 * 1.66053906660e-27 - me;
constexpr double ratio = me / mi, Ti = .1, T0 = 2., gamma_e = 5. / 3.;
inline const double v0 = std::sqrt(e / me);

struct Config {
    int n = 64;
    double length = .008, n0 = 2.8e15, B = -.010, cfl = .45, limiter = 2., seed = 0.;
    bool isothermal = false;
};
struct State {
    Field d, x, y, h;
    explicit State(int cells) : d(cells), x(cells), y(cells), h(cells) {}
};

inline double temperature(const State &s, int k) {
    double inv = 1. / s.d[k];
    return (gamma_e - 1) * inv * (s.h[k] - .5 * inv * (s.x[k] * s.x[k] + s.y[k] * s.y[k]));
}

// Outgoing half-space integrals of the drifting Maxwellian. u points
// out of the box, v is tangential. c2 = p/(m n). h is for electrons.
struct Flux {
    double d, x, y, h;
};
inline Flux wall(double d, double u, double v, double c2) {
    const double c = std::sqrt(c2), a = u / c;
    double m0 = .5 * std::erfc(-a * 0.7071067811865475);
    double m1 = u * m0 + c * 0.3989422804014327 * std::exp(-.5 * a * a);
    double m2 = u * m1 + c2 * m0, m3 = u * m2 + 2 * c2 * m1;
    return {d * m1, d * m2, d * v * m1, .5 * d * (m3 + (v * v + 2 * c2) * m1)};
}

inline double slope(double a, double b, double c, double theta) {
    double l = b - a, r = c - b;
    double m = std::min(.5 * std::abs(l + r), theta * std::min(std::abs(l), std::abs(r)));
    return l * r > 0 ? std::copysign(m, l) : 0.;
}

class Model {
    State ie, ee, flux;
    Field slopes[4];
    const int n, cells;
    const double factor, omega;

    // Normal numerical fluxes along one direction. Face k lies between
    // cells k and k+stride. The outermost cell slopes are zero.
    template <bool energy>
    void direction(const State &s, State &rhs, int stride, double speed, double c2, double &loss) {
        const bool along_x = stride == 1;
        const Field &x = along_x ? s.x : s.y, &y = along_x ? s.y : s.x;
        Field &rx = along_x ? rhs.x : rhs.y, &ry = along_x ? rhs.y : rhs.x;
        auto reconstruct = [&](const Field &f, Field &df) {
#pragma omp simd
            for (int k = stride; k < cells - stride; k++)
                df[k] = .5 * slope(f[k - stride], f[k], f[k + stride], cfg.limiter);
            for (int a = 0; a < n; a++) {
                int i = along_x ? a * n : a;
                df[i] = df[i + (n - 1) * stride] = 0.;
            }
        };
        auto &sd = slopes[0], &sx = slopes[1], &sy = slopes[2], &sh = slopes[3];
        reconstruct(s.d, sd);
        reconstruct(x, sx);
        reconstruct(y, sy);
        if constexpr (energy) {
            reconstruct(s.h, sh);
            // Revert a cell to constant reconstruction if either face
            // would have nonpositive internal energy.
#pragma omp simd
            for (int k = 0; k < cells; k++) {
                double a = 2 * (s.d[k] * s.h[k] + sd[k] * sh[k]) -
                           (x[k] * x[k] + sx[k] * sx[k] + y[k] * y[k] + sy[k] * sy[k]);
                double b = 2 * (s.d[k] * sh[k] + sd[k] * s.h[k] - x[k] * sx[k] - y[k] * sy[k]);
                double w = a <= std::abs(b) ? 0. : 1.;
                sd[k] *= w;
                sx[k] *= w;
                sy[k] *= w;
                sh[k] *= w;
            }
        }
        // Global Lax-Friedrichs flux, with separate wave speeds by species and axis.
        // In x, the dummy faces joining successive rows are never used.
#pragma omp simd
        for (int k = 0; k < cells - stride; k++) {
            int b = k + stride;
            double dl = s.d[k] + sd[k], dr = s.d[b] - sd[b];
            double xl = x[k] + sx[k], xr = x[b] - sx[b];
            double yl = y[k] + sy[k], yr = y[b] - sy[b];
            double il = 1. / dl, ir = 1. / dr, ul = xl * il, ur = xr * ir;
            double pl = c2 * dl, pr = c2 * dr;
            if constexpr (energy) {
                double hl = s.h[k] + sh[k], hr = s.h[b] - sh[b];
                pl = (gamma_e - 1) * (hl - .5 * il * (xl * xl + yl * yl));
                pr = (gamma_e - 1) * (hr - .5 * ir * (xr * xr + yr * yr));
                flux.h[k] = .5 * (ul * (hl + pl) + ur * (hr + pr) + speed * (hl - hr));
            }
            flux.d[k] = .5 * (xl + xr + speed * (dl - dr));
            flux.x[k] = .5 * (ul * xl + pl + ur * xr + pr + speed * (xl - xr));
            flux.y[k] = .5 * (ul * yl + ur * yr + speed * (yl - yr));
        }
        for (int a = 0; a < n; a++) {
            int i = along_x ? a * n : a, j = i + (n - 1) * stride;
            for (int sign : {-1, 1}) {
                int k = sign < 0 ? i : j;
                double inv = 1. / s.d[k];
                Flux out =
                    wall(s.d[k], sign * x[k] * inv, y[k] * inv, energy ? temperature(s, k) : c2);
                loss += out.d;
                int f = sign < 0 ? k : k - stride;
                rhs.d[k] += sign * flux.d[f] - out.d;
                rx[k] += sign * (flux.x[f] - out.x);
                ry[k] += sign * flux.y[f] - out.y;
                if constexpr (energy)
                    rhs.h[k] += sign * flux.h[f] - out.h;
            }
        }
        for (int row = along_x ? 0 : 1; row < (along_x ? n : n - 1); row++) {
            int begin = row * n + (along_x ? 1 : 0), end = (row + 1) * n - (along_x ? 1 : 0);
#pragma omp simd
            for (int k = begin; k < end; k++) {
                rhs.d[k] += flux.d[k - stride] - flux.d[k];
                rx[k] += flux.x[k - stride] - flux.x[k];
                ry[k] += flux.y[k - stride] - flux.y[k];
                if constexpr (energy)
                    rhs.h[k] += flux.h[k - stride] - flux.h[k];
            }
        }
    }

    template <bool energy> double transport(const State &s, State &rhs, double c2, double &loss) {
        double max_x = 0, max_y = 0;
#pragma omp simd reduction(max : max_x, max_y)
        for (int k = 0; k < cells; k++) {
            double inv = 1. / s.d[k];
            double sound = std::sqrt(energy ? gamma_e * temperature(s, k) : c2);
            max_x = std::max(max_x, std::abs(s.x[k]) * inv + sound);
            max_y = std::max(max_y, std::abs(s.y[k]) * inv + sound);
        }
        direction<energy>(s, rhs, 1, max_x, c2, loss);
        direction<energy>(s, rhs, n, max_y, c2, loss);
        return std::max(max_x, max_y);
    }

    double evaluate() {
        field();
#pragma omp simd
        for (int k = 0; k < cells; k++) {
            double ex = poisson.ex[k], ey = poisson.ey[k];
            ie.d[k] = ee.d[k] = 0.;
            ie.x[k] = ratio * ion.d[k] * ex;
            ie.y[k] = ratio * ion.d[k] * ey;
            ee.x[k] = -electron.d[k] * ex - omega * electron.y[k];
            ee.y[k] = -electron.d[k] * ey + omega * electron.x[k];
            ee.h[k] = -electron.x[k] * ex - electron.y[k] * ey;
        }
        double iloss = 0, eloss = 0;
        double si = transport<false>(ion, ie, ratio * Ti, iloss);
        double se = cfg.isothermal ? transport<false>(electron, ee, T0, eloss)
                                   : transport<true>(electron, ee, 0., eloss);
        // Unit square cells in scaled coordinates. Recycle each lost ion
        // as a stationary electron / ion pair uniformly over the box.
        double source = iloss / cells;
        for (int k = 0; k < cells; k++) {
            ie.d[k] += source;
            ee.d[k] += source;
            ee.h[k] += 1.5 * T0 * source;
        }
        // Bound both the acoustic CFL and the upper-hybrid oscillation.
        return cfg.cfl / std::max({si, se, std::sqrt(factor * peak_density + omega * omega)});
    }

    double peak_density = 1;
    State i0, e0;
    void combine(double dt, double w) {
        auto mix = [&](Field &u, const Field &initial, const Field &r) {
            for (int k = 0; k < cells; k++)
                u[k] = (1 - w) * initial[k] + w * (u[k] + dt * r[k]);
        };
        mix(ion.d, i0.d, ie.d);
        mix(ion.x, i0.x, ie.x);
        mix(ion.y, i0.y, ie.y);
        mix(electron.d, e0.d, ee.d);
        mix(electron.x, e0.x, ee.x);
        mix(electron.y, e0.y, ee.y);
        if (!cfg.isothermal)
            mix(electron.h, e0.h, ee.h);
        double peak = 0;
        for (int k = 0; k < cells; k++) {
            double t = te(k);
            if (!(ion.d[k] > 0 && electron.d[k] > 0 && t > 0 &&
                  std::isfinite(ion.d[k] + electron.d[k] + t) &&
                  std::isfinite(ion.x[k] + ion.y[k] + electron.x[k] + electron.y[k])))
                throw std::runtime_error("Nonphysical RK stage at cell " + std::to_string(k) +
                                         ", ne/n0=" + std::to_string(electron.d[k]) + ", Te=" +
                                         std::to_string(t) + ". Refine the grid or lower the CFL.");
            peak = std::max(peak, electron.d[k]);
        }
        peak_density = peak;
    }

  public:
    const Config cfg;
    const double dx;
    State ion, electron;
    Poisson poisson;
    explicit Model(Config c)
        : ie(c.n * c.n), ee(c.n * c.n), flux(c.n * c.n), n(c.n), cells(n * n),
          factor(e * c.n0 / eps0 * std::pow(c.length / n, 2)),
          omega(c.B * e / me * c.length / n / v0), i0(cells), e0(cells), cfg(c), dx(c.length / n),
          ion(cells), electron(cells), poisson(n) {
        for (auto &s : slopes)
            s.resize(cells);
        for (int k = 0; k < cells; k++) {
            double x = (k % n + .5) / n - .5, y = (k / n + .5) / n - .5;
            double d = 1 + c.seed * std::sin(2 * std::acos(-1.) * (x + 2 * y));
            peak_density = std::max(peak_density, d);
            ion.d[k] = electron.d[k] = d;
            electron.h[k] = 1.5 * T0 * d;
        }
    }
    double te(int k) const { return cfg.isothermal ? T0 : temperature(electron, k); }
    void field() {
        for (int k = 0; k < cells; k++)
            poisson.phi[k] = factor * (ion.d[k] - electron.d[k]);
        poisson.solve();
    }
    // Derivatives per unit dimensionless time, for verification.
    std::pair<State, State> residual() {
        evaluate();
        return {ie, ee};
    }
    // SSPRK(3,3), single step in physical seconds.
    double step(double limit) {
        i0 = ion;
        e0 = electron;
        double dt = std::min(evaluate(), limit * v0 / dx);
        combine(dt, 1.);
        evaluate();
        combine(dt, .25);
        evaluate();
        combine(dt, 2. / 3.);
        return dt * dx / v0;
    }
};
} // namespace hall

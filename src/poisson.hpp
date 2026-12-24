#pragma once
#include <cmath>
#include <stdexcept>
#include <vector>
#if __has_include(<fftw3.h>)
#include <fftw3.h>
#else
// FFTW3 double precision C ABI for Linux images with just the runtime library.
extern "C" {
struct fftw_plan_s;
using fftw_plan = fftw_plan_s *;
enum fftw_r2r_kind { FFTW_RODFT01 = 8, FFTW_RODFT10 = 9 };
fftw_plan fftw_plan_r2r_2d(int, int, double *, double *, fftw_r2r_kind, fftw_r2r_kind, unsigned);
void fftw_execute(const fftw_plan);
void fftw_destroy_plan(fftw_plan);
}
constexpr unsigned FFTW_ESTIMATE = 64;
#endif

namespace hall {
using Field = std::vector<double>;

// Inverse of the positive five-point -Laplacian with unit spacing,
// homogeneous Dirichlet data at the four faces, cell-centered unknowns.
// Sine basis sin(pi k (i+1/2)/N), k=1,...,N.
class Poisson {
    int n;
    Field weight;
    fftw_plan forward, inverse;

  public:
    Field phi, ex, ey;
    explicit Poisson(int size) : n(size), weight(n * n), phi(n * n), ex(n * n), ey(n * n) {
        auto plan = [this](fftw_r2r_kind kind) {
            return fftw_plan_r2r_2d(n, n, phi.data(), phi.data(), kind, kind, FFTW_ESTIMATE);
        };
        forward = plan(FFTW_RODFT10);
        inverse = plan(FFTW_RODFT01);
        if (!forward || !inverse)
            throw std::runtime_error("FFTW planning failed");
        Field lambda(n);
        for (int i = 0; i < n; i++)
            lambda[i] = 4 * std::pow(std::sin(std::acos(-1.) * (i + 1) / (2 * n)), 2);
        for (int j = 0; j < n; j++)
            for (int i = 0; i < n; i++)
                weight[j * n + i] = 1. / (4. * n * n * (lambda[i] + lambda[j]));
    }
    Poisson(const Poisson &) = delete;
    Poisson &operator=(const Poisson &) = delete;
    ~Poisson() {
        fftw_destroy_plan(forward);
        fftw_destroy_plan(inverse);
    }

    // Input RHS in phi. Return potential and field in volts per cell.
    void solve() {
        fftw_execute(forward);
        for (int k = 0; k < n * n; k++)
            phi[k] *= weight[k];
        fftw_execute(inverse);
        for (int j = 0; j < n; j++) {
            int row = j * n;
            for (int i = 0; i < n; i++) {
                int k = row + i;
                ex[k] = .5 * ((i ? phi[k - 1] : -phi[k]) - (i + 1 < n ? phi[k + 1] : -phi[k]));
                ey[k] = .5 * ((j ? phi[k - n] : -phi[k]) - (j + 1 < n ? phi[k + n] : -phi[k]));
            }
        }
    }
};
} // namespace hall

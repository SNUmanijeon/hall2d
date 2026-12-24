#include "model.hpp"
#include <iostream>
#include <numeric>

using namespace hall;
constexpr double pi = 3.141592653589793;

void check(bool ok, const char *message) {
    if (!ok)
        throw std::runtime_error(message);
}
void near(double value, double expected, double tol, const char *message) {
    if (!(std::abs(value - expected) <= tol)) {
        std::cerr << message << " got " << value << " expected " << expected << "\n";
        throw std::runtime_error(message);
    }
}
double sum(const Field &a) {
    return std::accumulate(a.begin(), a.end(), 0.);
}

double poisson_error(int n) {
    Poisson p(n);
    // Manufactured potential on the unit square. Distinct frequencies
    // test both field signs and the ordering of coordinates.
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++)
            p.phi[j * n + i] = 5 * pi * pi * std::sin(pi * (i + .5) / n) *
                               std::sin(2 * pi * (j + .5) / n) / (n * n);
    p.solve();
    double err = 0;
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++) {
            const double a = pi * (i + .5) / n, b = 2 * pi * (j + .5) / n;
            int k = j * n + i;
            err += std::pow(p.phi[k] - std::sin(a) * std::sin(b), 2) +
                   std::pow(n * p.ex[k] + pi * std::cos(a) * std::sin(b), 2) +
                   std::pow(n * p.ey[k] + 2 * pi * std::sin(a) * std::cos(b), 2);
        }
    return std::sqrt(err) / n;
}

double fluid_error(int n) {
    Config c;
    c.n = n;
    c.B = 0;
    Model m(c);
    // Smooth monotone data, p = n T0, constant velocity. Exclude
    // wall stencils. Compare both momentum components to -div(F).
    const double u = .25, v = -.17;
    for (int k = 0; k < n * n; k++) {
        double x = (k % n + .5) / n, y = (k / n + .5) / n;
        double d = std::exp(.7 * x - .8 * y);
        m.ion.d[k] = m.electron.d[k] = d;
        m.electron.x[k] = d * u;
        m.electron.y[k] = d * v;
        m.electron.h[k] = d * (1.5 * T0 + .5 * (u * u + v * v));
    }
    auto re = m.residual().second;
    double err = 0;
    for (int i = 2; i < n - 2; i++)
        for (int j = 2; j < n - 2; j++) {
            int k = j * n + i;
            double d = m.electron.d[k];
            double dx = d * .7, dy = -d * .8;
            err += std::pow(n * re.x[k] + (u * u + T0) * dx + u * v * dy, 2) +
                   std::pow(n * re.y[k] + (v * v + T0) * dy + u * v * dx, 2);
        }
    return std::sqrt(err) / (n - 4);
}

void walls_and_source() {
    Flux w = wall(1., 0., 0., T0);
    near(w.d, std::sqrt(T0 / (2 * pi)), 1e-14, "thermal wall loss");
    near(w.x, T0 / 2, 1e-14, "normal pressure");
    near(w.y, 0, 1e-14, "tangential wall momentum");
    near(w.h / w.d, 2 * T0, 1e-14, "escaping particle energy");
    // Direct integration of a shifted Maxwellian in the normal direction.
    for (double u : {-2., .7}) {
        double d = 0, x = 0, h = 0;
        for (int i = 0; i < 200000; i++) {
            double z = (i + .5) * 1e-4;
            double f = 1e-4 * z * std::exp(-.5 * (z - u) * (z - u) / T0) / std::sqrt(2 * pi * T0);
            d += f;
            x += z * f;
            h += .5 * (z * z + .3 * .3 + 2 * T0) * f;
        }
        Flux a = wall(1, u, .3, T0);
        near(a.d, d, 1e-9, "shifted mass flux");
        near(a.x, x, 1e-9, "shifted momentum flux");
        near(a.y, .3 * d, 1e-9, "shifted tangent flux");
        near(a.h, h, 1e-9, "shifted energy flux");
    }
    Config c;
    c.n = 13;
    Model m(c);
    auto [ri, re] = m.residual();
    double loss = 4 * c.n * std::sqrt(ratio * Ti / (2 * pi));
    near(sum(ri.d), 0, 1e-13, "conservative ion source");
    near(sum(re.d), loss - 4 * c.n * w.d, 1e-11, "net electron source");
    near(sum(re.h), 1.5 * T0 * loss - 4 * c.n * w.h, 1e-11, "net energy source");
}

void forces() {
    Config c;
    c.n = 18;
    Model m(c);
    for (int k = 0; k < c.n * c.n; k++) {
        m.electron.x[k] = .4;
        m.electron.y[k] = -.1;
        m.electron.h[k] += .085;
        m.ion.x[k] = .001;
    }
    int k = 5 * c.n + 4;
    auto [ri, re] = m.residual();
    double gyrofreq = e * c.B * m.dx / (me * v0);
    near(re.x[k], .1 * gyrofreq, 1e-14, "magnetic x");
    near(re.y[k], .4 * gyrofreq, 1e-14, "magnetic y");
    near(ri.y[k], 0, 1e-14, "ions unmagnetized");
    // Introduce a uniform ion excess, which produces only electric
    // forcing in the interior plus a spatially uniform energy source.
    for (double &d : m.ion.d)
        d += .01;
    auto [qi, qe] = m.residual();
    double ex = m.poisson.ex[k], ey = m.poisson.ey[k];
    check(ex < 0 && ey < 0, "positive charge creates outward field");
    near(qi.x[k], ratio * 1.01 * ex, 1e-14, "ion electric force");
    near(qe.y[k] - re.y[k], -ey, 1e-14, "electron electric force");
    near(qe.h[k] - 1.5 * T0 * qe.d[k], -.4 * ex + .1 * ey, 1e-14, "electrical work");
}

void evolution(bool fixed) {
    Config c;
    c.n = 24;
    c.length = .003;
    c.isothermal = fixed;
    Model m(c);
    for (int i = 0; i < 150; i++)
        check(m.step(1e-9) > 0, "positive timestep");
    m.field();
    check(m.poisson.phi[12 * 24 + 12] > 0, "sheath potential");
    near(sum(m.ion.d) / (24 * 24), 1., 1e-12, "ion number after RK");
    check(sum(m.electron.d) < 24 * 24, "electrons initially escape faster");
    for (int j = 0; j < 24; j++)
        for (int i = 0; i < 24; i++) {
            int k = j * 24 + i;
            near(m.electron.d[k], m.electron.d[i * 24 + 23 - j], 1e-10, "C4 symmetry");
            if (fixed)
                near(m.te(k), 2., 0, "isothermal closure");
        }
    if (!fixed)
        check(std::abs(m.te(0) - 2.) > .01, "thermal evolution");
}

int main() {
    for (auto f : {poisson_error, fluid_error}) {
        double coarse = f(24), fine = f(48);
        std::cout << (f == poisson_error ? "Poisson + E" : "Momentum transport")
                  << " RMS error (24,48): " << coarse << ", " << fine << " observed order "
                  << std::log2(coarse / fine) << '\n';
        check(coarse / fine > 3.7 && coarse / fine < 4.3, "second order spatial convergence");
    }
    walls_and_source();
    forces();
    evolution(false);
    evolution(true);
    std::cout << "Wall, source, force, sheath, symmetry and conservation checks passed.\n";
}

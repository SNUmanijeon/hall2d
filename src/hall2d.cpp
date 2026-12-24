#include "model.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
using namespace hall;
namespace fs = std::filesystem;

void output(Model &m, double time_us, int frame, const fs::path &dir, long steps) {
    m.field();
    int n = m.cfg.n;
    std::ostringstream name;
    name << "state_" << std::setfill('0') << std::setw(4) << frame << ".csv";
    std::ofstream file(dir / name.str());
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file << std::setprecision(12) << "# t_us=" << time_us << " B_G=" << m.cfg.B * 1e4
         << "\nx_m,y_m,ni,ne,phi,Te,ui,vi,ue,ve\n";
    auto &i = m.ion;
    auto &s = m.electron;
    double sum = 0, tmin = m.te(0), tmax = 0;
    for (int k = 0; k < n * n; k++) {
        sum += i.d[k];
        tmin = std::min(tmin, m.te(k));
        tmax = std::max(tmax, m.te(k));
        file << (k % n + .5) * m.dx << ',' << (k / n + .5) * m.dx << ',' << i.d[k] * m.cfg.n0 << ','
             << s.d[k] * m.cfg.n0 << ',' << m.poisson.phi[k] << ',' << m.te(k) << ','
             << v0 * i.x[k] / i.d[k] << ',' << v0 * i.y[k] / i.d[k] << ',' << v0 * s.x[k] / s.d[k]
             << ',' << v0 * s.y[k] / s.d[k] << '\n';
    }
    file.close();
    auto center = [&](const Field &a) {
        int l = (n - 1) / 2, r = n / 2;
        return .25 * (a[l * n + l] + a[r * n + l] + a[l * n + r] + a[r * n + r]);
    };
    std::cout << time_us << " us  step " << steps << "  ion drift " << sum / (n * n) - 1
              << "  center: " << center(m.poisson.phi) << " V, " << center(s.d) * m.cfg.n0 / 1e15
              << "e15/m3  Te[min,max] " << tmin << ", " << tmax << std::endl;
}

int main(int argc, char **argv) {
    double t = 0;
    try {
        Config c;
        fs::path dir = "results/energy";
        double duration = 1, interval = .1;
        for (int i = 1; i < argc; ++i) {
            std::string arg = argv[i];
            if (arg == "--isothermal") {
                c.isothermal = true;
                continue;
            }
            if (arg == "--help") {
                std::cout << "hall2d [--n 64] [--length-mm 8] [--n0 2.8e15] [--B-G -100] "
                             "[--isothermal] [--seed 0] [--cfl 0.45] [--limiter 2] "
                             "[--end-us 1] [--every-us 0.1] [--out results/energy]\n";
                return 0;
            }
            if (++i >= argc)
                throw std::invalid_argument("missing argument for " + arg);
            if (arg == "--out") {
                dir = argv[i];
                continue;
            }
            std::string value = argv[i];
            size_t pos;
            double v = std::stod(value, &pos);
            if (pos != value.size() || !std::isfinite(v))
                throw std::invalid_argument("bad value for " + arg);
            if (arg == "--n" && v >= 4 && v <= 4096 && v == std::floor(v))
                c.n = int(v);
            else if (arg == "--length-mm" && v > 0)
                c.length = v * 1e-3;
            else if (arg == "--n0" && v > 0)
                c.n0 = v;
            else if (arg == "--B-G")
                c.B = v * 1e-4;
            else if (arg == "--seed" && std::abs(v) < 1)
                c.seed = v;
            else if (arg == "--cfl" && v > 0 && v <= .5)
                c.cfl = v;
            else if (arg == "--limiter" && v >= 1 && v <= 2)
                c.limiter = v;
            else if (arg == "--end-us" && v > 0)
                duration = v;
            else if (arg == "--every-us" && v > 0)
                interval = v;
            else
                throw std::invalid_argument("invalid option or range: " + arg);
        }
        fs::create_directories(dir);
        if (fs::exists(dir / "state_0000.csv"))
            throw std::runtime_error("Existing run in " + dir.string() + " (choose another --out)");
        auto start = std::chrono::steady_clock::now();
        Model m(c);
        std::cout << "dx/lambda_D0 = " << m.dx / std::sqrt(eps0 * T0 / (c.n0 * e)) << std::endl;
        long steps = 0;
        output(m, 0, 0, dir, steps);
        for (int frame = 1;; frame++) {
            double target = std::min(duration, interval * frame);
            while (t < target * 1e-6 * (1 - 1e-14)) {
                t += m.step(target * 1e-6 - t);
                steps++;
            }
            output(m, target, frame, dir, steps);
            if (target >= duration * (1 - 1e-14))
                break;
        }
        std::cout << "Elapsed "
                  << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
                  << " s\n";
    } catch (const std::exception &err) {
        std::cerr << "At " << t * 1e6 << " us: " << err.what() << "\n";
        return 1;
    }
}

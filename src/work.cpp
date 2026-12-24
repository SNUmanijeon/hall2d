// Audit electron electrical work in energy-equation snapshots from the
// default study. Re-evaluate the actual semi-discrete solver at each state.
#include "model.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
using namespace hall;

void audit(const char *path) {
    std::ifstream in(path);
    std::string line, key;
    double t, gauss;
    std::getline(in, line);
    std::istringstream header(line);
    if (!(header >> key >> key) || key.find("t_us=") != 0)
        throw std::runtime_error("missing time");
    t = std::stod(key.substr(5));
    if (!(header >> key) || key.find("B_G=") != 0)
        throw std::runtime_error("missing field");
    gauss = std::stod(key.substr(4));
    std::getline(in, line);
    if (line != "x_m,y_m,ni,ne,phi,Te,ui,vi,ue,ve")
        throw std::runtime_error("wrong snapshot header");
    struct Cell {
        double x, y, ni, ne, phi, te, ui, vi, ue, ve;
    };
    std::vector<Cell> data;
    while (std::getline(in, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        Cell a;
        if (!(row >> a.x >> a.y >> a.ni >> a.ne >> a.phi >> a.te >> a.ui >> a.vi >> a.ue >> a.ve))
            throw std::runtime_error("invalid row");
        data.push_back(a);
    }
    Config c;
    c.B = gauss * 1e-4;
    int n = c.n = int(std::sqrt(data.size()));
    if (n < 4 || size_t(n * n) != data.size() || std::abs(2 * n * data[0].x - c.length) > 1e-10)
        throw std::runtime_error("expected square 8 mm simulation");
    Model m(c);
    for (int k = 0; k < n * n; k++) {
        auto &a = data[k];
        m.ion.d[k] = a.ni / c.n0;
        m.electron.d[k] = a.ne / c.n0;
        m.ion.x[k] = m.ion.d[k] * a.ui / v0;
        m.ion.y[k] = m.ion.d[k] * a.vi / v0;
        m.electron.x[k] = m.electron.d[k] * a.ue / v0;
        m.electron.y[k] = m.electron.d[k] * a.ve / v0;
        m.electron.h[k] =
            m.electron.d[k] * (1.5 * a.te + .5 * (a.ue * a.ue + a.ve * a.ve) / (v0 * v0));
    }
    auto re = m.residual().second;
    double ions = 0, wall_energy = 0;
    for (int i = 0; i < n; i++)
        for (int sign : {-1, 1})
            for (bool along_x : {true, false}) {
                int edge = sign < 0 ? 0 : n - 1;
                int k = along_x ? i * n + edge : edge * n + i;
                auto loss = [&](const State &s, double c2) {
                    return wall(s.d[k], sign * (along_x ? s.x[k] : s.y[k]) / s.d[k],
                                (along_x ? s.y[k] : s.x[k]) / s.d[k], c2);
                };
                ions += loss(m.ion, ratio * Ti).d;
                wall_energy += loss(m.electron, m.te(k)).h;
            }
    double cell = 0, face = 0, rate = 0;
    for (int k = 0; k < n * n; k++) {
        cell -= m.electron.x[k] * m.poisson.ex[k] + m.electron.y[k] * m.poisson.ey[k];
        // Summation by parts: boundary potential is zero. Use the continuity
        // residual without the source to obtain work from numerical fluxes.
        face += m.poisson.phi[k] * (re.d[k] - ions / (n * n));
        rate += re.h[k];
    }
    if (std::abs(rate - (cell + 1.5 * T0 * ions - wall_energy)) > 1e-9 * ions)
        throw std::runtime_error("electron budget does not close");
    std::cout << std::setprecision(10) << path << ',' << t << ',' << cell / ions << ','
              << face / ions << ',' << (cell - face) / ions << ',' << wall_energy / ions << ','
              << rate / ions << '\n';
}

int main(int argc, char **argv) {
    try {
        if (argc < 2)
            throw std::runtime_error("usage: build/work <energy snapshots...>");
        std::cout << "file,t_us,cell_work,flux_work,difference,wall_loss,rate\n";
        for (int j = 1; j < argc; j++)
            audit(argv[j]);
    } catch (const std::exception &err) {
        std::cerr << err.what() << "\n";
        return 1;
    }
}

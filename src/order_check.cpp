// 三分辨率收敛阶自检：二维平滑浅水自收敛，要求阶数 >= 1.8。
#include <cmath>
#include <cstdio>
#include <vector>
#include "rehearse/swe2d.hpp"
using namespace rehearse;

static Swe2D build(int nx, int ny) {
    Swe2D g;
    g.x0 = -1.5; g.y0 = -0.9; g.lx = 3.5; g.ly = 1.8;
    g.nx = nx; g.ny = ny; g.allocate();
    const double k = 2 * M_PI / 1.5, c = std::sqrt(kGravity * 0.5);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const double x = g.cell_x(i), y = g.cell_y(j);
            g.h[g.id(i, j)] = 0.5 + 0.02 * std::cos(k * x) * std::cos(k * y);
            g.p[g.id(i, j)] = 0.02 * c * std::cos(k * x) * std::cos(k * y);
        }
    return g;
}

int main() {
    const double T = 0.05;
    std::vector<std::pair<double, double>> probes;
    for (double x = -1; x <= 1; x += 0.25)
        for (double y = -0.5; y <= 0.5; y += 0.25)
            probes.push_back({x, y});
    auto sample = [&](Swe2D& g) {
        std::vector<double> v;
        for (auto& pr : probes) {
            double h, qx, qy;
            g.sample(pr.first, pr.second, h, qx, qy);
            v.push_back(h);
        }
        return v;
    };
    Swe2D fine = build(224, 116);
    fine.advance(T);
    auto fv = sample(fine);
    double prev = 0.0, prev_dx = 0.0;
    int rc = 0;
    for (int nx : {28, 56, 112}) {
        int ny = static_cast<int>(std::lround(nx * 1.8 / 3.5));
        Swe2D g = build(nx, ny);
        g.advance(T);
        auto v = sample(g);
        double l1 = 0;
        for (std::size_t i = 0; i < v.size(); ++i) l1 += std::fabs(v[i] - fv[i]);
        l1 /= v.size();
        const double dx = 3.5 / nx;
        if (prev > 0.0) {
            const double order = std::log(prev / l1) / std::log(prev_dx / dx);
            std::printf("nx=%d L1=%.4e 收敛阶=%.3f\n", nx, l1, order);
            if (order < 1.8) rc = 1;
        } else {
            std::printf("nx=%d L1=%.4e\n", nx, l1);
        }
        prev = l1; prev_dx = dx;
    }
    std::printf(rc == 0 ? "ORDER PASS\n" : "ORDER FAIL\n");
    return rc;
}

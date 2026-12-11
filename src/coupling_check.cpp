// 侧湾耦合端到端核验：主槽-侧湾共享界面的双向转移量、两水平方向动量、
// 不可回排截斷，以及两侧水量闭合。
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "rehearse/coupling.hpp"
#include "rehearse/csv.hpp"
#include "rehearse/swe1d.hpp"
#include "rehearse/swe2d.hpp"

using namespace rehearse;

int main(int argc, char** argv) {
    const std::string dir = argc > 1 ? argv[1] : "side_bay";
    auto ci = read_csv(dir + "/coupling_interface.csv",
                       {"face", "from_reach", "to_bay", "reach_x", "bay_x0",
                        "bay_y0", "bay_x1", "bay_y1",
                        "bay_discharge_direction", "may_reverse"});

    // 主槽：x<1.0 为湿段，水深 0.5，其余干床
    Swe1D reach;
    const int n = 40;
    reach.x.resize(n); reach.z.assign(n, 0.0);
    reach.h.resize(n); reach.q.assign(n, 0.0);
    reach.dx = 0.1;
    for (int i = 0; i < n; ++i) {
        reach.x[i] = i * 0.1;
        reach.h[i] = i < 10 ? 0.5 : 0.0;
    }
    reach.initial_volume = reach.total_volume();

    Swe2D bay;
    bay.x0 = 0.0; bay.y0 = -0.3; bay.lx = 0.5; bay.ly = 0.6;
    bay.nx = 10; bay.ny = 12; bay.allocate();

    int rc = 0;
    for (std::size_t row = 0; row < ci.rows.size(); ++row) {
        CouplingFace f = parse_coupling_face(ci, row);
        bind_bay_cells(f, bay);
        const double v0 = reach.total_volume() + bay.total_volume();
        const double dt = 0.01;
        for (int s = 0; s < 30; ++s) settle_coupling(f, reach, bay, 0.5, dt);
        const double v1 = reach.total_volume() + bay.total_volume();
        const double closure = std::fabs(v1 - v0);
        std::printf("%s -> %s: 累计转移体积=%.6f 动量=(%.3e,%.3e) 闭合残差=%.2e\n",
                    f.name.c_str(), f.to_bay.c_str(), f.accumulated_volume,
                    f.accumulated_mx, f.accumulated_my, closure);
        if (closure > 1e-12) rc = 1;
    }

    // 不可回排核验：主槽抽干、湾内有水，may_reverse=0 的界面净通量必须为零
    CouplingFace fb = parse_coupling_face(ci, 1);
    bind_bay_cells(fb, bay);
    for (auto& hh : reach.h) hh = 0.0;
    for (auto& hh : bay.h) hh = std::max(hh, 0.2);
    const double q = settle_coupling(fb, reach, bay, 0.5, 0.01);
    std::printf("不可回排界面反向通量=%.3e（要求为 0）\n", q);
    if (std::fabs(q) > 1e-12) rc = 1;
    std::printf(rc == 0 ? "COUPLING PASS\n" : "COUPLING FAIL\n");
    return rc;
}

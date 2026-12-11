// 主槽（1D）与二维侧湾之间的共享物理过水界面。
// 关键约束：每个界面在每个时间子步只结算一次；体积通量进入主槽单元的同时，
// 按界面法向把体积与两个水平方向动量计入湾内首排单元格，两侧符号相反。
// 不允许回排的界面在尾水顶托时只截到零，不制造反向流量。
#pragma once

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "csv.hpp"
#include "swe1d.hpp"
#include "swe2d.hpp"

namespace rehearse {

struct CouplingFace {
    std::string name;
    std::string to_bay;
    double reach_x = 0.0;
    double bay_x0 = 0.0, bay_y0 = 0.0;
    double bay_x1 = 0.0, bay_y1 = 0.0;
    double dir_x = 0.0, dir_y = 0.0;   // 湾内允许的正向单位向量（物理坐标）
    bool may_reverse = true;
    double coeff = 0.56;
    // 结算累计（体积 m^3，动量 m^4/s^2 量级，按实际界面宽度）
    double accumulated_volume = 0.0;
    double accumulated_mx = 0.0;
    double accumulated_my = 0.0;
    double last_flux = 0.0;             // 最近一步体积流量 m^3/s
    double face_width = 0.0;
    // 湾侧首排单元格索引（界面贴边的一列）
    std::vector<int> bay_cells;
};

inline CouplingFace parse_coupling_face(const CsvTable& t, std::size_t row) {
    CouplingFace f;
    f.name = t.rows[row][t.column("face")];
    f.to_bay = t.rows[row][t.column("to_bay")];
    f.reach_x = t.value(row, t.column("reach_x"));
    f.bay_x0 = t.value(row, t.column("bay_x0"));
    f.bay_y0 = t.value(row, t.column("bay_y0"));
    f.bay_x1 = t.value(row, t.column("bay_x1"));
    f.bay_y1 = t.value(row, t.column("bay_y1"));
    const std::string dir = t.rows[row][t.column("bay_discharge_direction")];
    if (dir == "east") { f.dir_x = 1.0; f.dir_y = 0.0; }
    else if (dir == "north") { f.dir_x = 0.0; f.dir_y = 1.0; }
    else throw std::runtime_error("未知侧湾排水方向: " + dir);
    f.may_reverse = t.value(row, t.column("may_reverse")) > 0.5;
    f.face_width = std::hypot(f.bay_x1 - f.bay_x0, f.bay_y1 - f.bay_y0);
    if (f.face_width <= 0.0) throw std::runtime_error("耦合界面长度为零: " + f.name);
    return f;
}

// 标记湾侧贴界面的单元格列（界面位于湾边界 x=x0 或 y=y0 上）。
inline void bind_bay_cells(CouplingFace& f, const Swe2D& bay) {
    f.bay_cells.clear();
    const bool vertical_face = std::fabs(f.bay_x1 - f.bay_x0) < 1e-12;
    if (vertical_face) {
        const int i = std::clamp(static_cast<int>((f.bay_x0 - bay.x0) / bay.dx), 0, bay.nx - 1);
        int ja = std::clamp(static_cast<int>((std::min(f.bay_y0, f.bay_y1) - bay.y0) / bay.dy), 0, bay.ny - 1);
        int jb = std::clamp(static_cast<int>((std::max(f.bay_y0, f.bay_y1) - bay.y0) / bay.dy), 0, bay.ny - 1);
        for (int j = ja; j <= jb; ++j) f.bay_cells.push_back(bay.id(i, j));
    } else {
        const int j = std::clamp(static_cast<int>((f.bay_y0 - bay.y0) / bay.dy), 0, bay.ny - 1);
        int ia = std::clamp(static_cast<int>((std::min(f.bay_x0, f.bay_x1) - bay.x0) / bay.dx), 0, bay.nx - 1);
        int ib = std::clamp(static_cast<int>((std::max(f.bay_x0, f.bay_x1) - bay.x0) / bay.dx), 0, bay.nx - 1);
        for (int i = ia; i <= ib; ++i) f.bay_cells.push_back(bay.id(i, j));
    }
}

// 单步耦合结算。Q 定义为自主槽进入侧湾为正（m^3/s）。
// 主槽按单宽孔流 q=C*a*sgn(dh)*sqrt(|dh|) 计算，再乘界面宽度；
// 湾侧首排平均水面参与水头差，两侧共用同一流量，同一时段入账。
inline double settle_coupling(CouplingFace& f, Swe1D& reach, Swe2D& bay,
                              double opening, double dt) {
    const std::size_t ic = reach.index_at(f.reach_x);
    const std::size_t ir = std::min(ic + 1, reach.h.size() - 1);
    // 主槽侧水头取界面相邻两单元平均水面
    double eta_reach = 0.0;
    int wet_reach = 0;
    for (std::size_t k = ic; k <= ir; ++k)
        if (reach.h[k] > kDryEps) { eta_reach += reach.eta(k); ++wet_reach; }
    if (wet_reach) eta_reach /= wet_reach;
    double eta_bay = 0.0;
    int wet_bay = 0;
    for (int k : f.bay_cells)
        if (bay.h[k] > kDryEps) { eta_bay += bay.eta(k); ++wet_bay; }
    if (wet_bay) eta_bay /= wet_bay;

    double q_per_width = 0.0;
    const double dh = eta_reach - eta_bay;
    if (std::fabs(dh) > 1e-12)
        q_per_width = f.coeff * opening * std::copysign(std::sqrt(std::fabs(dh)), dh);
    if (!f.may_reverse) q_per_width = std::max(q_per_width, 0.0);
    // 主槽侧完全干涸时不得从干床向湾内排水（湾侧干湿不影响主槽排水能力）
    if (wet_reach == 0 || eta_reach <= 0.0) q_per_width = std::min(q_per_width, 0.0);

    const double Q = q_per_width * f.face_width;
    // 主槽侧：从最近的湿单元格扣/补体积（单宽量，除以 dx 得水深变化）
    const double dvol_per_width = Q * dt;
    reach.h[ic] = std::max(0.0, reach.h[ic] - dvol_per_width / reach.dx);
    if (reach.h[ic] <= kDryEps) reach.q[ic] = 0.0;

    // 湾侧：体积与动量按界面法向分摊到首排单元格
    const double per_cell = Q / static_cast<double>(std::max<std::size_t>(1, f.bay_cells.size()));
    const double cell_area = bay.dx * bay.dy;
    for (int k : f.bay_cells) {
        bay.h[k] = std::max(0.0, bay.h[k] + per_cell * dt / cell_area);
        // 入流动量：rho 隐含为 1，按法向方向分解到两个水平分量
        bay.p[k] += per_cell * f.dir_x * dt / cell_area;
        bay.r[k] += per_cell * f.dir_y * dt / cell_area;
        if (!f.may_reverse && per_cell < 0.0) {
            // 不可回排界面已在上方截断，此处理论上不可达
            bay.p[k] -= per_cell * f.dir_x * dt / cell_area;
            bay.r[k] -= per_cell * f.dir_y * dt / cell_area;
        }
    }
    f.accumulated_volume += Q * dt;
    f.accumulated_mx += Q * f.dir_x * dt;
    f.accumulated_my += Q * f.dir_y * dt;
    f.last_flux = Q;
    return Q;
}

}  // namespace rehearse

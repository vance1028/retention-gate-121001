// 二维浅水有限体积求解器（笛卡尔均匀网格）。
// 状态：h、p=h*u（东向）、r=h*v（北向）；逐维二维 HLLC + minmod MUSCL，
// 干床由 HLLC 干波速处理，干单元格不获得任何质量。
// 侧湾通过显式共享界面与一维主槽耦合（coupling.hpp）：同一界面只结算一次，
// 体积通量与两个水平方向动量按界面法向同时入账，主槽侧与湾侧符号相反，
// 保证双向转移量在同一方向、同一时段闭合。
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "csv.hpp"

namespace rehearse {

struct Swe2D {
    double x0 = 0.0, y0 = 0.0, lx = 0.0, ly = 0.0;
    int nx = 0, ny = 0;
    double dx = 0.0, dy = 0.0;
    std::vector<double> h, p, r, z;
    double t = 0.0;
    double cfl = 0.45;
    // 速度物理上限（满水重力波尺度），allocate 时确定；近干动量规整用
    double velocity_cap = 5.0;

    inline int id(int i, int j) const { return i + j * nx; }
    inline double eta(int k) const { return z[k] + h[k]; }

    void allocate() {
        dx = lx / nx; dy = ly / ny;
        h.assign(nx * ny, 0.0);
        p.assign(nx * ny, 0.0);
        r.assign(nx * ny, 0.0);
        z.assign(nx * ny, 0.0);
        // 初始为干床时上限取保守缺省，init 后可由调用方按最大水深刷新
        double hmax = 0.0;
        for (double v : h) hmax = std::max(hmax, v);
        if (hmax > 0.0) velocity_cap = 3.0 * std::sqrt(kGravity * hmax);
    }

    // 按当前最大水深刷新速度上限（初始化湿场后调用）
    void refresh_velocity_cap() {
        double hmax = 0.0;
        for (double v : h) hmax = std::max(hmax, v);
        velocity_cap = std::max(velocity_cap, 3.0 * std::sqrt(kGravity * std::max(hmax, kDryEps)));
    }

    double cell_x(int i) const { return x0 + (i + 0.5) * dx; }
    double cell_y(int j) const { return y0 + (j + 0.5) * dy; }

    // 完整二维 HLLC：axis='x' 时法向动量是 p、切向是 r；'y' 时反之。
    // v_phys 为与水深无关的表观速度物理上限，用于近干动量规整。
    static void hllc(char axis, double hl, double qnl, double qtl,
                     double hr, double qnr, double qtr, double v_phys,
                     double& fh, double& fqn, double& fqt) {
        const double un_l = hl > kDryEps ? qnl / hl : 0.0;
        const double un_r = hr > kDryEps ? qnr / hr : 0.0;
        const double ut_l = hl > kDryEps ? qtl / hl : 0.0;
        const double ut_r = hr > kDryEps ? qtr / hr : 0.0;
        const double al = hl > kDryEps ? std::sqrt(kGravity * hl) : 0.0;
        const double ar = hr > kDryEps ? std::sqrt(kGravity * hr) : 0.0;
        if (hl <= kDryEps && hr <= kDryEps) { fh = fqn = fqt = 0.0; return; }
        // 近干状态速度规整：表观速度限制在固定物理上限（满水重力波尺度），
        // 该上限与当地水深无关，切断 h→0 时的动量奇异，不影响正常流态
        auto cap_velocity = [&](double hh, double& qn, double& qt) {
            if (hh <= kDryEps) { qn = 0.0; qt = 0.0; return; }
            const double un = qn / hh, ut = qt / hh;
            const double sp = std::hypot(un, ut);
            if (sp > v_phys) { const double f = v_phys / sp; qn = hh * un * f; qt = hh * ut * f; }
        };
        cap_velocity(hl, qnl, qtl);
        cap_velocity(hr, qnr, qtr);
        // 单侧干床：Toro 干床 HLLC（Stoker 波速，保证正性与正确水锋速度）
        if (hr <= kDryEps) {
            const double sL = un_l - al, sStar = un_l + 2.0 * al;
            if (sL >= 0.0) {
                fh = hl * un_l;
                fqn = hl * un_l * un_l + 0.5 * kGravity * hl * hl;
                fqt = hl * un_l * ut_l;
                return;
            }
            if (sStar <= 0.0) { fh = fqn = fqt = 0.0; return; }
            const double hs = hl * (un_l - sL) / (sStar - sL);  // =4/9 h_l
            fh = hs * sStar;
            fqn = hs * sStar * sStar + 0.5 * kGravity * hs * hs;
            fqt = hs * sStar * ut_l;
            return;
        }
        if (hl <= kDryEps) {
            const double sR = un_r + ar, sStar = un_r - 2.0 * ar;
            if (sR <= 0.0) {
                fh = hr * un_r;
                fqn = hr * un_r * un_r + 0.5 * kGravity * hr * hr;
                fqt = hr * un_r * ut_r;
                return;
            }
            if (sStar >= 0.0) { fh = fqn = fqt = 0.0; return; }
            const double hs = hr * (sR - un_r) / (sR - sStar);
            fh = hs * sStar;
            fqn = hs * sStar * sStar + 0.5 * kGravity * hs * hs;
            fqt = hs * sStar * ut_r;
            return;
        }
        // 双侧湿：Davis/Toro 统一波速
        double sl, sr;
        {
            const double astar = std::sqrt(
                0.5 * kGravity * (hl + hr) *
                (1.0 + 0.25 * (un_r - un_l) * (un_r - un_l) /
                           (0.5 * kGravity * (hl + hr))));
            sl = std::min(un_l - al, un_r - astar);
            sr = std::max(un_r + ar, un_l + astar);
        }
        if (sl >= 0.0) {
            fh = hl * un_l;
            fqn = hl * un_l * un_l + 0.5 * kGravity * hl * hl;
            fqt = hl * un_l * ut_l;
            return;
        }
        if (sr <= 0.0) {
            fh = hr * un_r;
            fqn = hr * un_r * un_r + 0.5 * kGravity * hr * hr;
            fqt = hr * un_r * ut_r;
            return;
        }
        double sstar;
        const double dl = hl * (sl - un_l), dr = hr * (sr - un_r);
        if (std::fabs(dl - dr) < 1e-14) sstar = 0.5 * (un_l + un_r);
        else sstar = (kGravity * (hr - hl) + qnl * (sl - un_l) +
                      qnr * (un_r - sr)) / (dl - dr);
        double hs, us, vs;
        if (sstar >= 0.0) {
            hs = hl * (sl - un_l) / (sl - sstar);
            us = sstar; vs = ut_l;
        } else {
            hs = hr * (sr - un_r) / (sr - sstar);
            us = sstar; vs = ut_r;
        }
        fh = hs * us;
        fqn = hs * us * us + 0.5 * kGravity * hs * hs;
        fqt = hs * us * vs;
        (void)axis;
    }

    double max_dt(double) const {
        // 各向同性 CFL：1/dt = max[|u|/dx+|v|/dy + c(1/dx+1/dy)]。
        // 近干单元速度按物理重力波尺度封顶，防止干锋过渡层的动量奇异使 dt 塌缩
        double cmax = 0.0;
        for (int k = 0; k < nx * ny; ++k)
            cmax = std::max(cmax, std::sqrt(kGravity * std::max(h[k], 0.0)));
        const double vcap = 2.0 * cmax;
        double inv = 0.0;
        for (int k = 0; k < nx * ny; ++k) {
            if (h[k] <= kDryEps) continue;
            double u = p[k] / h[k], v = r[k] / h[k];
            const double sp = std::hypot(u, v);
            if (sp > vcap && sp > 0.0) { const double f = vcap / sp; u *= f; v *= f; }
            const double c = std::sqrt(kGravity * h[k]);
            inv = std::max(inv, std::fabs(u) / dx + std::fabs(v) / dy +
                                    c * (1.0 / dx + 1.0 / dy));
        }
        return inv > 0.0 ? cfl / inv : std::numeric_limits<double>::infinity();
    }

    double max_speed() const {
        double cmax = 0.0;
        for (int k = 0; k < nx * ny; ++k)
            cmax = std::max(cmax, std::sqrt(kGravity * std::max(h[k], 0.0)));
        const double cap = 3.0 * cmax + 1.0;
        double amax = 0.0;
        for (int k = 0; k < nx * ny; ++k) {
            if (h[k] <= kDryEps) continue;
            const double u = p[k] / h[k], v = r[k] / h[k];
            amax = std::max(amax, std::fabs(u) + std::fabs(v) +
                                      std::sqrt(kGravity * h[k]));
        }
        return std::min(amax, cap);
    }

    double total_volume() const {
        double v = 0.0;
        for (double hh : h) v += hh;
        return v * dx * dy;
    }

    // 单方向原地扫掠：axis='x' 法向动量 p/切向 r；'y' 法向 r/切向 p。
    void sweep(char axis, double dt) {
        const bool xaxis = axis == 'x';
        const int n1 = xaxis ? nx : ny;
        const int n2 = xaxis ? ny : nx;
        const double dcell = xaxis ? dx : dy;
        auto at = [&](int a, int b) { return xaxis ? id(a, b) : id(b, a); };
        std::vector<double> fh(n1 + 1), fqn(n1 + 1), fqt(n1 + 1);
        for (int b = 0; b < n2; ++b) {
            fh.assign(n1 + 1, 0.0); fqn.assign(n1 + 1, 0.0); fqt.assign(n1 + 1, 0.0);
            for (int face = 0; face <= n1; ++face) {
                if (face == 0 || face == n1) {  // 透射边界
                    const int s = face == 0 ? 0 : n1 - 1;
                    const int k = at(s, b);
                    if (h[k] <= kDryEps) continue;
                    const double un = xaxis ? p[k] / h[k] : r[k] / h[k];
                    const double ut = xaxis ? r[k] / h[k] : p[k] / h[k];
                    fh[face] = h[k] * un;
                    fqn[face] = h[k] * un * un + 0.5 * kGravity * h[k] * h[k];
                    fqt[face] = h[k] * un * ut;
                    continue;
                }
                const int l = face - 1, rr = face;
                const int kl = at(l, b), kr = at(rr, b);
                double hl = h[kl], hr = h[kr];
                double qnl = xaxis ? p[kl] : r[kl];
                double qnr = xaxis ? p[kr] : r[kr];
                double qtl = xaxis ? r[kl] : p[kl];
                double qtr = xaxis ? r[kr] : p[kr];
                // 仅当法向四邻域都明显湿润（深水，远离干锋过渡层）时启用二阶重构，
                // 斜锋面附近一律退化为一阶，避免跨方向干锋污染动量
                const bool smooth =
                    l > 0 && rr + 1 < n1 &&
                    h[at(l - 1, b)] > kWetEps && hl > kWetEps &&
                    hr > kWetEps && h[at(rr + 1, b)] > kWetEps;
                if (smooth) {
                    const double zf = std::max(z[kl], z[kr]);
                    double el = z[kl] + hl, er = z[kr] + hr;
                    double el2 = z[at(l - 1, b)] + h[at(l - 1, b)];
                    double er2 = z[at(rr + 1, b)] + h[at(rr + 1, b)];
                    hl = std::max(0.0, el + 0.5 * minmod(el - el2, er - el) - zf);
                    hr = std::max(0.0, er - 0.5 * minmod(er - el, er2 - er) - zf);
                    const int klm = at(l - 1, b), krp = at(rr + 1, b);
                    // 全部斜率基于原始邻域值，避免重构过程中的相互污染
                    const double qnl_m = xaxis ? p[klm] : r[klm];
                    const double qnr_p = xaxis ? p[krp] : r[krp];
                    const double qtl_m = xaxis ? r[klm] : p[klm];
                    const double qtr_p = xaxis ? r[krp] : p[krp];
                    const double qnl_0 = qnl, qnr_0 = qnr, qtl_0 = qtl, qtr_0 = qtr;
                    qnl = qnl_0 + 0.5 * minmod(qnl_0 - qnl_m, qnr_0 - qnl_0);
                    qnr = qnr_0 - 0.5 * minmod(qnr_0 - qnl_0, qnr_p - qnr_0);
                    qtl = qtl_0 + 0.5 * minmod(qtl_0 - qtl_m, qtr_0 - qtl_0);
                    qtr = qtr_0 - 0.5 * minmod(qtr_0 - qtl_0, qtr_p - qtr_0);
                }
                hllc(axis, hl, qnl, qtl, hr, qnr, qtr, velocity_cap,
                     fh[face], fqn[face], fqt[face]);
            }
            for (int a = 0; a < n1; ++a) {
                const int k = at(a, b);
                h[k] -= dt * (fh[a + 1] - fh[a]) / dcell;
                double& qn = xaxis ? p[k] : r[k];
                double& qt = xaxis ? r[k] : p[k];
                qn -= dt * (fqn[a + 1] - fqn[a]) / dcell;
                qt -= dt * (fqt[a + 1] - fqt[a]) / dcell;
                if (h[k] < 0.0 && h[k] > -1e-9) h[k] = 0.0;
                if (h[k] <= kDryEps) {
                    h[k] = std::max(0.0, h[k]); p[k] = 0.0; r[k] = 0.0;
                } else {
                    // 统一速度规整：表观速度限制在物理上限，防止近干动量奇异。
                    // 不做额外水深衰减，避免人为损失干锋动量与水量
                    const double u = p[k] / h[k], v = r[k] / h[k];
                    const double sp = std::hypot(u, v);
                    if (sp > velocity_cap) {
                        const double f = velocity_cap / sp;
                        p[k] *= f; r[k] *= f;
                    }
                }
                if (!std::isfinite(h[k]) || !std::isfinite(p[k]) ||
                    !std::isfinite(r[k]))
                    throw std::runtime_error("二维浅水推进出现非有限状态");
            }
        }
    }

    // 标准 SSP-RK2：u1=u+dt L(u)；u2=u1+dt L(u1)；u=(u+u2)/2
    void advance(double t_end) {
        while (t < t_end - 1e-13) {
            double dt = max_dt(0.0);
            if (!std::isfinite(dt)) dt = t_end - t;
            dt = std::min(dt, t_end - t);
            const std::vector<double> h0 = h, p0 = p, r0 = r;
            // 第一子步：u1 = u0 + dt L(u0)
            sweep('x', dt); sweep('y', dt);
            // 保存 u1，第二子步从 u1 出发
            const std::vector<double> h1 = h, p1 = p, r1 = r;
            sweep('x', dt); sweep('y', dt);  // u2 = u1 + dt L(u1)
            for (int k = 0; k < nx * ny; ++k) {
                h[k] = 0.5 * (h0[k] + h[k]);
                p[k] = 0.5 * (p0[k] + p[k]);
                r[k] = 0.5 * (r0[k] + r[k]);
                if (h[k] <= kDryEps) {
                    h[k] = std::max(0.0, h[k]); p[k] = 0.0; r[k] = 0.0;
                }
                if (!std::isfinite(h[k]) || !std::isfinite(p[k]) ||
                    !std::isfinite(r[k]))
                    throw std::runtime_error("二维浅水推进出现非有限状态");
            }
            (void)h1; (void)p1; (void)r1;
            t += dt;
        }
    }

    // 斜入射平面干床水锋初始化：法向 n=(cn,sn)，湿区法向坐标 < shift，水深 h0。
    void init_oblique_front(double cn, double sn, double h0, double shift) {
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const double ncoord = cell_x(i) * cn + cell_y(j) * sn;
                if (ncoord < shift) h[id(i, j)] = h0;
            }
        refresh_velocity_cap();
    }

    // 物理坐标处双线性采样
    void sample(double sx, double sy, double& hh, double& qx, double& qy) const {
        const double fx = (sx - x0) / dx - 0.5;
        const double fy = (sy - y0) / dy - 0.5;
        int i0 = static_cast<int>(std::floor(fx));
        int j0 = static_cast<int>(std::floor(fy));
        const double wx = fx - i0, wy = fy - j0;
        i0 = std::clamp(i0, 0, nx - 1); j0 = std::clamp(j0, 0, ny - 1);
        const int i1 = std::min(i0 + 1, nx - 1), j1 = std::min(j0 + 1, ny - 1);
        auto bil = [&](const std::vector<double>& f) {
            return (f[id(i0, j0)] * (1 - wx) + f[id(i1, j0)] * wx) * (1 - wy) +
                   (f[id(i0, j1)] * (1 - wx) + f[id(i1, j1)] * wx) * wy;
        };
        hh = bil(h); qx = bil(p); qy = bil(r);
    }

    // 沿给定法向方向，湿区最远的法向坐标。
    double front_position(double cn, double sn) const {
        double nmax = -std::numeric_limits<double>::infinity();
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i)
                if (h[id(i, j)] > kDryEps)
                    nmax = std::max(nmax, cell_x(i) * cn + cell_y(j) * sn);
        return nmax;
    }
};

}  // namespace rehearse

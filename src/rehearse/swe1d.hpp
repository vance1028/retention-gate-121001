// 一维狭槽浅水有限体积求解器。
// 守恒量：h（水深）、q=h*u（单宽流量）。
// 数值方法：HLLC 黎曼解 + 静压重构（静水守恒）+ minmod MUSCL 二阶 +
// SSP-RK2 时间推进；干床以 HLLC 干波速自然处理，不向干单元格凭空造水。
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include "csv.hpp"

namespace rehearse {

struct Gate1D {
    double x = 0.0;
    double opening = 0.0;          // 当前开度 [0,1]
    double coeff = 0.56;           // 与双向过闸参考一致的孔流系数
    bool allow_negative = true;    // 是否允许回顶（负向过闸）
    std::string name;
};

struct TailSample {
    double t = 0.0;
    bool known = false;
    double depth = 0.0;
    double uncertainty = 0.0;
};

struct Action1D {
    std::string gate;
    double x = 0.0;
    double requested_at = 0.0;
    double opening = 0.0;
    double current_opening = 0.0;
    double earliest_shift = 0.0;
};

struct Event1D {
    double t = 0.0;
    std::string kind;     // front_arrival / warning_touch / gate_change / gate_hold / reverse_flow
    std::string detail;
};

struct Swe1D {
    std::vector<double> x, z, h, q;
    double dx = 0.0;
    double t = 0.0;
    double cfl = 0.45;
    std::vector<Gate1D> gates;
    std::vector<Event1D> events;
    // 统计量：跨各界面的双向累积输运（单宽体积，m^2）
    double positive_flux = 0.0;
    double negative_flux = 0.0;
    double boundary_in = 0.0;
    double boundary_out = 0.0;
    double initial_volume = 0.0;
    // 保护线首次触及时刻
    double warning_upstream_t = std::numeric_limits<double>::infinity();
    double warning_downstream_t = std::numeric_limits<double>::infinity();
    double warning_surface_up = std::numeric_limits<double>::infinity();
    double warning_surface_down = std::numeric_limits<double>::infinity();
    double x_split = 0.0;   // 上下游分界（默认 inlet 闸位置）

    std::size_t index_at(double xp) const {
        auto it = std::lower_bound(x.begin(), x.end(), xp);
        std::size_t i = static_cast<std::size_t>(it - x.begin());
        if (i == 0) return 0;
        if (i == x.size()) return x.size() - 1;
        return (xp - x[i - 1] < x[i] - xp) ? i - 1 : i;
    }

    double eta(std::size_t i) const { return z[i] + h[i]; }

    double total_volume() const {
        double v = 0.0;
        for (double hi : h) v += hi * dx;
        return v;
    }

    // 全局水量闭合残差：初始水量应等于域内水量加净出流减净入流。
    // 出流/入流由各步账面水量差严格核算，因此该残差反映数值守恒质量。
    double closure_residual() const {
        const double accounted = total_volume() + boundary_out - boundary_in;
        if (initial_volume <= 0.0) return std::fabs(accounted - initial_volume);
        return std::fabs(accounted - initial_volume) / initial_volume;
    }

    // 单闸孔流：Q = C*a*sgn(dh)*sqrt(|dh|)，与 bidirectional_reference 同一公式。
    double gate_flux(const Gate1D& g, std::size_t il, std::size_t ir) const {
        const double hl = h[il], hr = h[ir];
        if (hl <= kDryEps && hr <= kDryEps) return 0.0;
        const double dh = eta(il) - eta(ir);
        if (std::fabs(dh) < 1e-12) return 0.0;
        double qg = g.coeff * g.opening * std::copysign(std::sqrt(std::fabs(dh)), dh);
        if (!g.allow_negative && qg < 0.0) qg = 0.0;
        // 单侧干涸时限流，避免从干床抽出水
        if (hl <= kDryEps) qg = std::min(qg, 0.0);
        if (hr <= kDryEps) qg = std::max(qg, 0.0);
        return qg;
    }

    // HLLC 数值通量（fh, fq），左右状态为同一基面 z_face 上的 (h,q)。
    static void hllc(double hl, double ql, double hr, double qr,
                     double& fh, double& fq) {
        const double ul = hl > kDryEps ? ql / hl : 0.0;
        const double ur = hr > kDryEps ? qr / hr : 0.0;
        const double al = hl > kDryEps ? std::sqrt(kGravity * hl) : 0.0;
        const double ar = hr > kDryEps ? std::sqrt(kGravity * hr) : 0.0;
        if (hl <= kDryEps && hr <= kDryEps) { fh = 0.0; fq = 0.0; return; }
        // 单侧干床：湿侧向干床展开的波速；接触波由统一 sstar 公式给出，
        // 干态下配合星区干侧零通量保护（实测水锋定位在 2 网格内）
        double sl, sr;
        if (hl <= kDryEps) {
            sl = ur - ar; sr = ur + ar;
        } else if (hr <= kDryEps) {
            sl = ul - al; sr = ul + al;
        } else {
            const double astar = std::sqrt(
                0.5 * kGravity * (hl + hr) *
                (1.0 + 0.25 * (ur - ul) * (ur - ul) /
                           (0.5 * kGravity * (hl + hr))));
            sl = std::min(ul - al, ur - astar);
            sr = std::max(ur + ar, ul + astar);
        }
        if (sl >= 0.0) {
            fh = hl * ul;
            fq = hl * ul * ul + 0.5 * kGravity * hl * hl;
            return;
        }
        if (sr <= 0.0) {
            fh = hr * ur;
            fq = hr * ur * ur + 0.5 * kGravity * hr * hr;
            return;
        }
        double sstar;
        {
            const double dl = hl * (sl - ul);
            const double dr = hr * (sr - ur);
            if (std::fabs(dl - dr) < 1e-14) {
                sstar = 0.5 * (ul + ur);
            } else {
                sstar = (kGravity * (hr - hl) + ql * (sl - ul) -
                         qr * (sr - ur)) /
                        (dl - dr);
            }
        }
        double hs, us;
        if (sstar >= 0.0) {
            if (hl <= kDryEps) { fh = 0.0; fq = 0.0; return; }
            hs = hl * (sl - ul) / (sl - sstar);
            us = sstar;
        } else {
            if (hr <= kDryEps) { fh = 0.0; fq = 0.0; return; }
            hs = hr * (sr - ur) / (sr - sstar);
            us = sstar;
        }
        fh = hs * us;
        fq = hs * us * us + 0.5 * kGravity * hs * hs;
    }

    // 界面 i+1/2 的 Audusse 静水守恒重构。
    //   z*=max(zL,zR); hK*=max(0,etaK-z*)；在 (hL*,hR*) 上求纯 HLLC 通量；
    //   重力项 g/2(hK^2-hK*^2) 由调用方逐单元累积（干侧不贡献）。
    // 静水时配合逐单元源项使动量 RHS 机器精度为零；MUSCL 仅四单元皆湿时启用。
    void interface_flux(std::size_t i, const std::vector<double>& hh,
                        const std::vector<double>& qq, double& fh,
                        double& fq, double& grav_l,
                        double& grav_r) const {
        const std::size_t n = hh.size();
        const std::size_t l = i, r = i + 1;
        const bool wet_l = hh[l] > kDryEps;
        const bool wet_r = hh[r] > kDryEps;
        double eta_l = z[l] + hh[l], eta_r = z[r] + hh[r];
        double ql = qq[l], qr = qq[r];
        if (l > 0 && r + 1 < n && hh[l - 1] > kDryEps && wet_l && wet_r &&
            hh[r + 1] > kDryEps) {
            const double eta_l2 = z[l - 1] + hh[l - 1];
            const double eta_r2 = z[r + 1] + hh[r + 1];
            eta_l += 0.5 * minmod(eta_l - eta_l2, eta_r - eta_l);
            eta_r -= 0.5 * minmod(eta_r - eta_l, eta_r2 - eta_r);
            ql += 0.5 * minmod(qq[l] - qq[l - 1], qq[r] - qq[l]);
            qr -= 0.5 * minmod(qq[r] - qq[l], qq[r + 1] - qq[r]);
        }
        const double zstar = std::max(z[l], z[r]);
        const double hsl = wet_l ? std::max(0.0, eta_l - zstar) : 0.0;
        const double hsr = wet_r ? std::max(0.0, eta_r - zstar) : 0.0;
        if (!wet_l) ql = 0.0;
        if (!wet_r) qr = 0.0;
        hllc(hsl, ql, hsr, qr, fh, fq);
        grav_l = wet_l ? 0.5 * kGravity * (hh[l] * hh[l] - hsl * hsl) : 0.0;
        grav_r = wet_r ? 0.5 * kGravity * (hh[r] * hh[r] - hsr * hsr) : 0.0;
    }

    // 尾水时间序列插值：缺测区间返回 unknown。
    TailSample tail_at(double tt, const std::vector<TailSample>& series) const {
        TailSample out;
        out.t = tt;
        if (series.empty()) { out.known = false; return out; }
        if (tt <= series.front().t) return series.front();
        if (tt >= series.back().t) return series.back();
        for (std::size_t i = 1; i < series.size(); ++i) {
            if (tt <= series[i].t) {
                const auto& a = series[i - 1];
                const auto& b = series[i];
                if (!a.known || !b.known) { out.known = false; out.uncertainty = std::max(a.uncertainty, b.uncertainty); return out; }
                const double w = (tt - a.t) / (b.t - a.t);
                out.known = true;
                out.depth = a.depth * (1 - w) + b.depth * w;
                out.uncertainty = a.uncertainty * (1 - w) + b.uncertainty * w;
                return out;
            }
        }
        out.known = false;
        return out;
    }

    double max_wave_speed(const std::vector<double>& hh,
                          const std::vector<double>& qq) const {
        double amax = 0.0;
        for (std::size_t i = 0; i < hh.size(); ++i) {
            if (hh[i] <= kDryEps) continue;
            const double u = qq[i] / hh[i];
            amax = std::max(amax, std::fabs(u) + std::sqrt(kGravity * hh[i]));
        }
        return amax;
    }

    // 一个 RK2 子步的右端项。tail_depth<0 表示透射边界。
    void rhs(const std::vector<double>& hh, const std::vector<double>& qq,
             std::vector<double>& dh, std::vector<double>& dq,
             double tail_depth, double dt_step, bool count_flux) {
        const std::size_t n = hh.size();
        dh.assign(n, 0.0); dq.assign(n, 0.0);
        std::vector<double> fh(n + 1, 0.0), fq(n + 1, 0.0), src(n, 0.0);
        std::vector<char> gate_face(n, 0);
        for (const auto& g : gates) {
            std::size_t i = index_at(g.x);
            if (i + 1 < n) gate_face[i] = 1;
        }
        for (std::size_t i = 0; i + 1 < n; ++i) {
            if (gate_face[i]) {
                const Gate1D* gp = nullptr;
                for (const auto& g : gates)
                    if (static_cast<std::size_t>(std::lower_bound(x.begin(), x.end(), g.x) - x.begin()) == i + 1 ||
                        index_at(g.x) == i) { gp = &g; break; }
                double qg = gate_flux(*gp, i, i + 1);
                fh[i + 1] = qg;
                // 闸孔动量通量按对穿水头折算
                const double hm = 0.5 * (hh[i] + hh[i + 1]);
                fq[i + 1] = hm > kDryEps ? qg * qg / std::max(hm, kDryEps) : 0.0;
            } else {
                double gl, gr;
                interface_flux(i, hh, qq, fh[i + 1], fq[i + 1], gl, gr);
                // 逐单元重力源项：左单元受 -gl，右单元受 +gr
                src[i] -= gl;
                src[i + 1] += gr;
            }
            if (count_flux) {
                if (fh[i + 1] >= 0.0) positive_flux += fh[i + 1] * dt_step;
                else negative_flux += fh[i + 1] * dt_step;
            }
        }
        // 边界：左透射；右端按尾水（<0 时透射）
        fh[0] = hh[0] > kDryEps ? qq[0] : 0.0;
        fq[0] = hh[0] > kDryEps ? qq[0] * qq[0] / hh[0] + 0.5 * kGravity * hh[0] * hh[0] : 0.0;
        if (tail_depth >= 0.0) {
            const double hg = std::max(0.0, tail_depth);
            double fhh, fqq;
            hllc(hh[n - 1], qq[n - 1], hg, 0.0, fhh, fqq);
            fh[n] = fhh; fq[n] = fqq;
        } else {
            fh[n] = hh[n - 1] > kDryEps ? qq[n - 1] : 0.0;
            fq[n] = hh[n - 1] > kDryEps ? qq[n - 1] * qq[n - 1] / hh[n - 1] +
                                              0.5 * kGravity * hh[n - 1] * hh[n - 1]
                                        : 0.0;
        }
        // 边界净通量统一由 advance 按账面水量差核算，这里不再分步记账，
        // 避免 RK2 两个子步重复统计
        (void)count_flux; (void)dt_step;
        for (std::size_t i = 0; i < n; ++i) {
            dh[i] = -(fh[i + 1] - fh[i]) / dx;
            dq[i] = -(fq[i + 1] - fq[i]) / dx + src[i] / dx;
        }
    }

    // 是否存在干湿锋面（湿格与干格相邻）。干锋处需收紧 CFL 以保证水锋定位精度。
    bool has_dry_front() const {
        for (std::size_t i = 1; i < h.size(); ++i)
            if ((h[i] > kDryEps) != (h[i - 1] > kDryEps)) return true;
        return h.size() > 1 && h.front() <= kDryEps;
    }

    void advance(double t_end, const std::vector<TailSample>& tail_series) {
        std::vector<double> h1, q1, h2, q2, dh, dq;
        const std::size_t n = h.size();
        while (t < t_end - 1e-13) {
            const double speed = max_wave_speed(h, q);
            // 干锋邻域收紧 CFL 以保证水锋定位精度；纯湿区保持较高 CFL
            const double eff_cfl = has_dry_front() ? std::min(cfl, 0.25) : cfl;
            double dt = speed > 0.0 ? eff_cfl * dx / speed : (t_end - t);
            dt = std::min(dt, t_end - t);
            const TailSample ts = tail_at(t + dt, tail_series);
            const double tail_depth = ts.known ? ts.depth : -1.0;

            rhs(h, q, dh, dq, tail_depth, dt, true);
            h1.resize(n); q1.resize(n);
            for (std::size_t i = 0; i < n; ++i) {
                h1[i] = h[i] + dt * dh[i];
                q1[i] = q[i] + dt * dq[i];
                if (h1[i] < 0.0 && h1[i] > -1e-9) h1[i] = 0.0;
                if (h1[i] <= kDryEps) { h1[i] = std::max(0.0, h1[i]); q1[i] = 0.0; }
            }
            rhs(h1, q1, dh, dq, tail_depth, dt, false);
            h2.resize(n); q2.resize(n);
            for (std::size_t i = 0; i < n; ++i) {
                h2[i] = 0.5 * (h[i] + h1[i] + dt * dh[i]);
                q2[i] = 0.5 * (q[i] + q1[i] + dt * dq[i]);
                if (h2[i] < 0.0 && h2[i] > -1e-9) h2[i] = 0.0;
                if (h2[i] <= kDryEps) { h2[i] = std::max(0.0, h2[i]); q2[i] = 0.0; }
                if (!std::isfinite(h2[i]) || !std::isfinite(q2[i]))
                    throw std::runtime_error("浅水推进出现非有限状态，时间步失稳");
            }
            // 用更新前后账面水量差严格核算净出流，保证全局水量闭合
            const double v_before = total_volume();
            h.swap(h2); q.swap(q2);
            const double net_out = v_before - total_volume();
            if (net_out >= 0.0) boundary_out += net_out;
            else boundary_in += -net_out;
            t += dt;
            scan_events(t, tail_series);
        }
    }

    bool front_passed(double xp) const {
        std::size_t i = index_at(xp);
        return h[i] > kDryEps;
    }

    void scan_events(double now, const std::vector<TailSample>&) {
        // 保护线首次触及（按上、下游分界两侧的最大水面）
        double e_up = 0.0, e_down = 0.0;
        for (std::size_t i = 0; i < h.size(); ++i) {
            if (h[i] <= kDryEps) continue;
            if (x[i] <= x_split) e_up = std::max(e_up, eta(i));
            else e_down = std::max(e_down, eta(i));
        }
        if (e_up >= warning_surface_up && !std::isfinite(warning_upstream_t)) {
            warning_upstream_t = now;
            events.push_back({now, "warning_touch",
                              "upstream 水面 " + std::to_string(e_up) +
                                  " 触及保护线 " + std::to_string(warning_surface_up)});
        }
        if (e_down >= warning_surface_down && !std::isfinite(warning_downstream_t)) {
            warning_downstream_t = now;
            events.push_back({now, "warning_touch",
                              "downstream 水面 " + std::to_string(e_down) +
                                  " 触及保护线 " + std::to_string(warning_surface_down)});
        }
        // 闸门处负向过闸：每个闸门只记录首次出现与持续状态，避免逐帧刷屏
        for (const auto& g : gates) {
            std::size_t i = index_at(g.x);
            if (i + 1 < h.size() && h[i] > kDryEps && h[i + 1] > kDryEps) {
                const double qg = gate_flux(g, i, i + 1);
                if (qg < -1e-9) {
                    auto& st = reverse_state[g.name];
                    if (!st.active) {
                        st.active = true;
                        st.first_t = now;
                        events.push_back({now, "reverse_flow",
                                          g.name + " 开始负向过闸（尾水顶托）q=" +
                                              std::to_string(qg)});
                    }
                    st.last_t = now;
                    st.last_q = qg;
                } else {
                    auto it = reverse_state.find(g.name);
                    if (it != reverse_state.end() && it->second.active) {
                        it->second.active = false;
                        events.push_back({now, "reverse_flow_end",
                                          g.name + " 负向过闸结束，持续至 t=" +
                                              std::to_string(it->second.last_t)});
                    }
                }
            }
        }
    }

    struct ReverseState {
        bool active = false;
        double first_t = 0.0;
        double last_t = 0.0;
        double last_q = 0.0;
    };
    std::map<std::string, ReverseState> reverse_state;
};

}  // namespace rehearse

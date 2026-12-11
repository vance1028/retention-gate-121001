// 双闸 0D 调度引擎与约束核验。
// 额定曲线来自 rating_runs.csv（双线性插值，不向表外外推）；闸门开度按
// paired_schedule / 现场动作在生效时窗内阶跃。水量按两段独立账面积分，
// 过闸可为负（尾水回顶），不可回排的联通段只截到零。
#pragma once

#include <algorithm>
#include <cmath>
#include <map>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "csv.hpp"
#include "swe1d.hpp"

namespace rehearse {

struct RatingPoint {
    double head_up, head_down, opening, discharge;
};

struct RatingTable {
    std::string gate;
    std::vector<double> tail_heads;
    std::vector<double> openings;
    std::map<std::pair<double, double>, double> q;
    double fixed_head_up = 0.0;

    double lookup(double head_down, double opening) const {
        auto pick = [](const std::vector<double>& v, double x, double& w) {
            auto it = std::lower_bound(v.begin(), v.end(), x);
            if (it == v.begin()) { w = 0.0; return std::make_pair(v.front(), v.front()); }
            if (it == v.end()) { w = 0.0; return std::make_pair(v.back(), v.back()); }
            const double hi = *it, lo = *(it - 1);
            w = (x - lo) / (hi - lo);
            return std::make_pair(lo, hi);
        };
        double wh, wo;
        auto hl = pick(tail_heads, head_down, wh);
        auto op = pick(openings, opening, wo);
        const double q00 = q.at({hl.first, op.first});
        const double q01 = q.at({hl.first, op.second});
        const double q10 = q.at({hl.second, op.first});
        const double q11 = q.at({hl.second, op.second});
        const double qlo = q00 * (1 - wo) + q01 * wo;
        const double qhi = q10 * (1 - wo) + q11 * wo;
        return qlo * (1 - wh) + qhi * wh;
    }

    bool out_of_range(double head_down, double opening) const {
        return head_down < tail_heads.front() || head_down > tail_heads.back() ||
               opening < openings.front() || opening > openings.back();
    }
};

inline RatingTable load_rating(const CsvTable& t, const std::string& gate) {
    RatingTable rt;
    rt.gate = gate;
    std::vector<RatingPoint> pts;
    const auto cg = t.column("gate"), ch = t.column("head_up"),
               ct = t.column("tail_head"), co = t.column("opening"),
               cq = t.column("observed_discharge");
    for (std::size_t i = 0; i < t.rows.size(); ++i) {
        if (t.rows[i][cg] != gate) continue;
        RatingPoint p{t.value(i, ch), t.value(i, ct), t.value(i, co), t.value(i, cq)};
        pts.push_back(p);
        rt.tail_heads.push_back(p.head_down);
        rt.openings.push_back(p.opening);
        rt.q[{p.head_down, p.opening}] = p.discharge;
    }
    if (pts.empty()) throw std::runtime_error("额定曲线缺少闸门: " + gate);
    std::sort(rt.tail_heads.begin(), rt.tail_heads.end());
    rt.tail_heads.erase(std::unique(rt.tail_heads.begin(), rt.tail_heads.end()),
                        rt.tail_heads.end());
    std::sort(rt.openings.begin(), rt.openings.end());
    rt.openings.erase(std::unique(rt.openings.begin(), rt.openings.end()),
                      rt.openings.end());
    rt.fixed_head_up = pts.front().head_up;
    for (const auto& p : pts)
        if (std::fabs(p.head_up - rt.fixed_head_up) > 1e-12)
            throw std::runtime_error("额定曲线水头上游必须固定，闸门 " + gate);
    return rt;
}

struct ScheduleStep {
    int step = 0;
    std::string gate;
    double opening = 0.0;
    double planned_at = 0.0;
    double latest_at = 0.0;
    double earliest_motion = 0.0;
    bool still_committed = false;
    // 核验结果
    bool feasible = false;
    std::string verdict;
    double feasible_from = 0.0;
    double feasible_to = 0.0;
};

struct ReachContract {
    std::string reach;
    double max_storage = 0.0;
    double assigned_reserve = 0.0;
    double protected_until = 0.0;
};

struct BranchObligation {
    std::string branch;
    bool can_import = false;
    bool can_export = false;
    double remaining_volume = 0.0;
    double window_start = 0.0;
    double window_end = 0.0;
    std::string linked_gate;
};

struct GaugeRecord {
    std::string source;
    double at_sec = 0.0;
    double observed_at = 0.0;
    bool known = false;
    double boundary = 0.0;
    std::string status;
};

struct TimeAnchor {
    std::string source;
    double local_ts = 0.0;
    double reference_ts = 0.0;
    double error_sec = 0.0;
};

// 入流过程（gate_balance 参考精确式）：0.38 + 0.12 sin^2(pi t)
inline constexpr double kPi = 3.14159265358979323846;

inline double inlet_rate(double t) {
    return 0.38 + 0.12 * std::sin(kPi * t) * std::sin(kPi * t);
}

struct GateState0D {
    double transfer_opening = 0.2;   // 初始开度（额定表最低档）
    double tail_opening = 0.2;
};

struct ReplayPoint {
    double t = 0.0;
    double upstream_storage = 0.0;
    double downstream_storage = 0.0;
    double inlet = 0.0;
    double transfer = 0.0;
    double outlet = 0.0;
    double tail_depth = 0.0;
    bool tail_known = false;
};

// 0D 两闸积分。tail_series 缺测时按未知处理（不置零），调用方决定策略。
struct Replay0D {
    RatingTable transfer_rating;
    RatingTable tail_rating;
    GateState0D gate;
    std::vector<ReplayPoint> points;
    // 保护库容首次耗尽时刻
    double upstream_protect_t = std::numeric_limits<double>::infinity();
    double downstream_protect_t = std::numeric_limits<double>::infinity();

    double transfer_rate(double /*s_up*/, double s_down, double opening) const {
        // 上游水位用额定表固定水头，下游水位直接取账面水深；表外截断并标记
        double q = transfer_rating.lookup(s_down, opening);
        // 负向过闸：尾水高于上游时允许回顶，按对称孔流律给负值
        const double dh = transfer_rating.fixed_head_up - s_down;
        if (dh < 0.0) q = -transfer_rating.lookup(std::min(s_down, transfer_rating.tail_heads.back()), opening);
        return q;
    }

    double outlet_rate(double s_down, double tail_depth, double opening,
                       bool tail_known) const {
        if (!tail_known) return 0.0;  // 缺测不臆造排出能力
        const double dh = s_down - tail_depth;
        double q = tail_rating.lookup(std::max(tail_depth, tail_rating.tail_heads.front()),
                                      opening);
        if (dh <= 0.0) {
            // 尾水顶托：保留负向过闸可能
            q = -tail_rating.lookup(std::min(s_down, tail_rating.tail_heads.back()),
                                    opening);
        }
        return q;
    }

    void run(double t_end, double dt, double s_up0, double s_dn0,
             const std::vector<TailSample>& tail_series,
             const std::vector<ScheduleStep>& steps,
             const std::vector<ReachContract>& contracts) {
        double su = s_up0, sd = s_dn0;
        points.clear();
        const int n = static_cast<int>(std::round(t_end / dt));
        for (int k = 0; k <= n; ++k) {
            const double t = k * dt;
            // 动作生效
            for (const auto& s : steps) {
                if (std::fabs(s.planned_at - t) < dt * 0.5) {
                    if (s.gate == "transfer") gate.transfer_opening = s.opening;
                    if (s.gate == "tail") gate.tail_opening = s.opening;
                }
            }
            const TailSample ts = sample_tail(t, tail_series);
            const double q_in = inlet_rate(t);
            const double q_tr = transfer_rate(su, sd, gate.transfer_opening);
            const double q_out = outlet_rate(sd, ts.depth, gate.tail_opening, ts.known);
            points.push_back({t, su, sd, q_in, q_tr, q_out, ts.depth, ts.known});
            for (const auto& c : contracts) {
                const double limit = c.max_storage - c.assigned_reserve;
                if (c.reach == "upstream" && su >= limit &&
                    !std::isfinite(upstream_protect_t))
                    upstream_protect_t = t;
                if (c.reach == "downstream" && sd >= limit &&
                    !std::isfinite(downstream_protect_t))
                    downstream_protect_t = t;
            }
            if (k == n) break;
            su += dt * (q_in - q_tr);
            sd += dt * (q_tr - q_out);
            if (su < 0.0) su = 0.0;
            if (sd < 0.0) sd = 0.0;
        }
    }

    static TailSample sample_tail(double t, const std::vector<TailSample>& s) {
        TailSample out;
        out.t = t;
        if (s.empty()) { out.known = false; return out; }
        if (t <= s.front().t) return s.front();
        if (t >= s.back().t) return s.back();
        for (std::size_t i = 1; i < s.size(); ++i) {
            if (t <= s[i].t) {
                if (!s[i - 1].known || !s[i].known) {
                    out.known = false;
                    out.uncertainty = std::max(s[i - 1].uncertainty, s[i].uncertainty);
                    return out;
                }
                const double w = (t - s[i - 1].t) / (s[i].t - s[i - 1].t);
                out.known = true;
                out.depth = s[i - 1].depth * (1 - w) + s[i].depth * w;
                out.uncertainty = s[i - 1].uncertainty * (1 - w) + s[i].uncertainty * w;
                return out;
            }
        }
        out.known = false;
        return out;
    }
};

}  // namespace rehearse

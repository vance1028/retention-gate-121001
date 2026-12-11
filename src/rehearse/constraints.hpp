// 调度约束核验：把预演结果与保护库容、动作时窗、对时误差、缺测观测结合，
// 给出每个动作的可办/维持/改约判定与独立可验证的开度或等待区间。
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "schedule.hpp"

namespace rehearse {

struct ActionVerdict {
    int step = 0;
    std::string gate;
    double planned_at = 0.0;
    std::string status;        // feasible / hold_current / reschedule / needs_observation
    double feasible_from = 0.0;
    double feasible_to = 0.0;
    double opening_min = 0.0;
    double opening_max = 0.0;
    std::string reason;
};

struct ConstraintReport {
    std::vector<ActionVerdict> verdicts;
    double upstream_protected_volume = 0.0;
    double downstream_protected_volume = 0.0;
    bool tailwater_complete = true;
    std::vector<double> observation_gaps;   // 缺测时窗
};

// 时间锚点对时核验：两路仪器误差区间在动作时刻重叠时，动作时点不可按收文先后排序。
// 返回该动作在参考时间轴上的不确定半宽。
inline double timing_uncertainty(double action_ref_time,
                                 const std::vector<TimeAnchor>& anchors) {
    double half = 0.0;
    for (const auto& a : anchors) {
        // 仅采用与动作时刻邻近（0.2 s 内）的锚点误差
        if (std::fabs(a.reference_ts - action_ref_time) <= 0.25)
            half = std::max(half, a.error_sec);
    }
    return half;
}

// 判断某时段尾水观测是否完整（无缺测间隔覆盖）。
inline bool tailwater_known_throughout(double t0, double t1,
                                       const std::vector<TailSample>& series) {
    for (const auto& s : series)
        if (s.t >= t0 && s.t <= t1 && !s.known) return false;
    return true;
}

// 核心核验：基于 0D 预演账面与合同/义务，逐步判定动作。
inline ConstraintReport evaluate_schedule(
    const std::vector<ScheduleStep>& steps,
    const std::vector<ReachContract>& contracts,
    const std::vector<BranchObligation>& branches,
    const std::vector<TailSample>& tail,
    const std::vector<TimeAnchor>& anchors,
    const Replay0D& replay,
    double horizon) {
    ConstraintReport rep;
    for (const auto& c : contracts) {
        if (c.reach == "upstream") rep.upstream_protected_volume = c.assigned_reserve;
        if (c.reach == "downstream") rep.downstream_protected_volume = c.assigned_reserve;
    }
    // 缺测时窗
    for (std::size_t i = 1; i < tail.size(); ++i)
        if (!tail[i].known || !tail[i - 1].known)
            rep.observation_gaps.push_back(tail[i].t);
    rep.tailwater_complete = rep.observation_gaps.empty();

    // 预演账面（按时间索引）
    auto storage_at = [&](double t, bool upstream) {
        if (replay.points.empty()) return 0.0;
        std::size_t k = 0;
        while (k + 1 < replay.points.size() && replay.points[k + 1].t <= t) ++k;
        return upstream ? replay.points[k].upstream_storage
                        : replay.points[k].downstream_storage;
    };
    auto limit_of = [&](const std::string& reach) {
        for (const auto& c : contracts)
            if (c.reach == reach) return c.max_storage - c.assigned_reserve;
        return std::numeric_limits<double>::infinity();
    };

    for (const auto& s : steps) {
        ActionVerdict v;
        v.step = s.step; v.gate = s.gate; v.planned_at = s.planned_at;
        const double half = timing_uncertainty(s.planned_at, anchors);
        const double t_lo = s.earliest_motion;
        const double t_hi = s.latest_at;

        // 动作时刻落在尾水缺测窗口：需要补观测
        const bool observed = tailwater_known_throughout(
            std::max(0.0, s.planned_at - half), s.planned_at + half, tail);

        // 该闸门关联的联通段义务
        const BranchObligation* ob = nullptr;
        for (const auto& b : branches)
            if (b.linked_gate == s.gate) ob = &b;

        // 上下游账面在动作时刻是否仍有保护余量
        const double su = storage_at(s.planned_at, true);
        const double sd = storage_at(s.planned_at, false);
        const bool up_ok = su < limit_of("upstream");
        const bool down_ok = sd < limit_of("downstream");

        if (!observed) {
            v.status = "needs_observation";
            v.feasible_from = s.earliest_motion;
            v.feasible_to = s.latest_at;
            v.opening_min = 0.0; v.opening_max = s.opening;
            v.reason = "动作时窗与尾水缺测区间重叠，需补一段观测后再排；"
                       "已排且仍承诺的动作凭既有余量保留";
        } else if (s.still_committed) {
            // 已承诺动作与上游蓄水安排相容，优先保留；同时独立标注余量风险
            v.status = "feasible_committed";
            v.feasible_from = t_lo; v.feasible_to = t_hi;
            v.opening_min = 0.0; v.opening_max = s.opening;
            v.reason = up_ok && down_ok
                ? "已承诺动作，保护库容满足，按计划保留"
                : "已承诺动作优先保留；注意动作时刻保护库容偏紧，"
                  "若迟到尾水改变排出能力需在 latest_at 前复核";
        } else if (up_ok && down_ok &&
                   (!ob || (ob->remaining_volume > 0.0 &&
                            s.planned_at >= ob->window_start &&
                            s.planned_at <= ob->window_end))) {
            v.status = "feasible";
            v.feasible_from = t_lo; v.feasible_to = t_hi;
            v.opening_min = 0.0; v.opening_max = s.opening;
            v.reason = "保护库容与联通段义务均满足，可独立办理";
        } else {
            // 不可兑现：给可独立验证的等待区间（在 latest_at 内寻找账面回落的窗口）
            double from = s.planned_at, to = -1.0;
            for (double tt = s.planned_at; tt <= std::min(s.latest_at, horizon);
                 tt += 0.01) {
                const bool u = storage_at(tt, true) < limit_of("upstream");
                const bool d = storage_at(tt, false) < limit_of("downstream");
                if (u && d) { from = tt; to = std::min(tt + 0.1, s.latest_at); break; }
            }
            if (to >= 0.0) {
                v.status = "reschedule";
                v.feasible_from = from; v.feasible_to = to;
                v.opening_min = 0.0; v.opening_max = s.opening;
                v.reason = "原时刻保护库容/联通段余量不足，给出容积允许时限内的改约区间";
            } else {
                v.status = "hold_current";
                v.feasible_from = s.earliest_motion; v.feasible_to = s.latest_at;
                v.opening_min = v.opening_max = 0.0;  // 维持当前开度
                v.reason = "时窗内无可用库容，维持当前开度，不按计划流向扣库存";
            }
        }
        rep.verdicts.push_back(v);
    }
    return rep;
}

}  // namespace rehearse

// 夹具数据加载：把不可信 CSV 解析成求解器/调度引擎使用的强类型结构。
// 所有缺测字段显式保留为未知，绝不以零值顶替尾水水位。
#pragma once

#include <limits>
#include <string>
#include <vector>

#include "csv.hpp"
#include "schedule.hpp"
#include "swe1d.hpp"

namespace rehearse {

struct InitialField1D {
    std::vector<double> x, z, h, hu;
};

inline InitialField1D load_initial_1d(const std::string& path) {
    auto t = read_csv(path, {"x", "z", "h", "hu"});
    InitialField1D f;
    const std::size_t n = t.rows.size();
    f.x.resize(n); f.z.resize(n); f.h.resize(n); f.hu.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        f.x[i] = t.value(i, 0);
        f.z[i] = t.value(i, 1);
        const double hh = t.value(i, 2);
        if (hh < 0.0) throw std::runtime_error("初始水深为负: " + path);
        f.h[i] = hh;
        f.hu[i] = t.value(i, 3);
        if (hh <= kDryEps && std::fabs(f.hu[i]) > 0.0)
            throw std::runtime_error("干单元格携带非零流量: " + path);
    }
    for (std::size_t i = 1; i < n; ++i)
        if (f.x[i] <= f.x[i - 1])
            throw std::runtime_error("初始场 x 必须严格递增: " + path);
    return f;
}

inline std::vector<TailSample> load_tailwater(const std::string& path) {
    auto t = read_csv(path, {"sample_sec", "water_depth_m", "uncertainty_m"});
    std::vector<TailSample> s;
    double last_t = -std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < t.rows.size(); ++i) {
        TailSample ts;
        ts.t = t.value(i, 0);
        if (ts.t <= last_t) throw std::runtime_error("尾水采样时刻必须递增: " + path);
        last_t = ts.t;
        double depth;
        ts.known = parse_optional(t.rows[i][1], depth);
        if (ts.known) {
            if (depth < 0.0) throw std::runtime_error("尾水水深为负: " + path);
            ts.depth = depth;
        }
        ts.uncertainty = t.value(i, 2);
        s.push_back(ts);
    }
    return s;
}

struct CapacityLine {
    std::string reservoir;
    double free_volume_per_width;
    double warning_surface;
};

inline std::vector<CapacityLine> load_capacity(const std::string& path) {
    auto t = read_csv(path,
                      {"reservoir", "free_volume_per_width_m2", "warning_surface_m"});
    std::vector<CapacityLine> out;
    for (std::size_t i = 0; i < t.rows.size(); ++i)
        out.push_back({t.rows[i][0], t.value(i, 1), t.value(i, 2)});
    return out;
}

inline std::vector<Action1D> load_trial_schedule(const std::string& path) {
    auto t = read_csv(path,
                      {"gate", "x_m", "requested_at_sec", "opening_fraction",
                       "current_opening", "earliest_shift_sec"});
    std::vector<Action1D> out;
    for (std::size_t i = 0; i < t.rows.size(); ++i) {
        Action1D a;
        a.gate = t.rows[i][0];
        a.x = t.value(i, 1);
        a.requested_at = t.value(i, 2);
        a.opening = t.value(i, 3);
        a.current_opening = t.value(i, 4);
        a.earliest_shift = t.value(i, 5);
        if (a.opening < 0.0 || a.opening > 1.0 ||
            a.current_opening < 0.0 || a.current_opening > 1.0)
            throw std::runtime_error("闸门开度必须落在 [0,1]: " + path);
        out.push_back(a);
    }
    return out;
}

struct GateInitial {
    double position_m;
    double start_s;
    double opening_fraction;
};

inline std::vector<GateInitial> load_gate_initial(const std::string& path) {
    auto t = read_csv(path, {"position_m", "start_s", "opening_fraction"});
    std::vector<GateInitial> out;
    for (std::size_t i = 0; i < t.rows.size(); ++i) {
        GateInitial g{t.value(i, 0), t.value(i, 1), t.value(i, 2)};
        if (g.opening_fraction < 0.0 || g.opening_fraction > 1.0)
            throw std::runtime_error("初始闸门开度越界: " + path);
        out.push_back(g);
    }
    return out;
}

inline std::vector<ScheduleStep> load_paired_schedule(const std::string& path) {
    auto t = read_csv(path, {"step", "gate", "opening", "planned_at", "latest_at",
                             "earliest_motion", "still_committed"});
    std::vector<ScheduleStep> out;
    for (std::size_t i = 0; i < t.rows.size(); ++i) {
        ScheduleStep s;
        s.step = static_cast<int>(t.value(i, 0));
        s.gate = t.rows[i][1];
        s.opening = t.value(i, 2);
        s.planned_at = t.value(i, 3);
        s.latest_at = t.value(i, 4);
        s.earliest_motion = t.value(i, 5);
        s.still_committed = t.value(i, 6) > 0.5;
        if (s.opening < 0.0 || s.opening > 1.0)
            throw std::runtime_error("双闸开度越界: " + path);
        out.push_back(s);
    }
    return out;
}

inline std::vector<ReachContract> load_volume_contract(const std::string& path) {
    auto t = read_csv(path, {"reach", "max_storage", "assigned_reserve",
                             "protected_until"});
    std::vector<ReachContract> out;
    for (std::size_t i = 0; i < t.rows.size(); ++i)
        out.push_back({t.rows[i][0], t.value(i, 1), t.value(i, 2), t.value(i, 3)});
    return out;
}

inline std::vector<BranchObligation> load_branch_obligations(const std::string& path) {
    auto t = read_csv(path, {"branch", "can_import", "can_export",
                             "remaining_volume", "window_start", "window_end",
                             "linked_gate"});
    std::vector<BranchObligation> out;
    for (std::size_t i = 0; i < t.rows.size(); ++i)
        out.push_back({t.rows[i][0],
                       t.value(i, 1) > 0.5, t.value(i, 2) > 0.5,
                       t.value(i, 3), t.value(i, 4), t.value(i, 5),
                       t.rows[i][6]});
    return out;
}

inline std::vector<GaugeRecord> load_gauges(const std::string& path) {
    auto t = read_csv(path,
                      {"source", "at_sec", "observed_at", "boundary", "status"});
    std::vector<GaugeRecord> out;
    for (std::size_t i = 0; i < t.rows.size(); ++i) {
        GaugeRecord g;
        g.source = t.rows[i][0];
        g.at_sec = t.value(i, 1);
        g.observed_at = t.value(i, 2);
        double b;
        g.known = parse_optional(t.rows[i][3], b);
        g.boundary = g.known ? b : 0.0;
        g.status = t.rows[i][4];
        out.push_back(g);
    }
    return out;
}

inline std::vector<TimeAnchor> load_time_anchors(const std::string& path) {
    auto t = read_csv(path, {"source", "local_ts", "reference_ts", "error_sec"});
    std::vector<TimeAnchor> out;
    for (std::size_t i = 0; i < t.rows.size(); ++i)
        out.push_back({t.rows[i][0], t.value(i, 1), t.value(i, 2), t.value(i, 3)});
    return out;
}

}  // namespace rehearse

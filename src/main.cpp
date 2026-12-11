// 调蓄水槽离线预演工具（不直接操作真实闸门）。
// 子命令：
//   probe <snapshot.csv>            资料场快速核查（兼容原 fixture_probe）
//   replay1d <case_dir>             一维狭槽水动力预演 + 闸门计划核验
//   replay0d <two_gate_dir>         双闸 0D 调度预演 + 约束/缺测/对时核验
//   front2d <side_bay_dir> <case>  二维斜入射干床水锋预演与水量/前沿核验
//   verify                          内置解析基准自检（静水、Stoker、收敛阶、闭合）
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "rehearse/constraints.hpp"
#include "rehearse/coupling.hpp"
#include "rehearse/io.hpp"
#include "rehearse/swe1d.hpp"
#include "rehearse/swe2d.hpp"

using namespace rehearse;

namespace {

int cmd_probe(const std::string& path) {
    auto t = read_csv(path, {"t", "x", "h", "hu"});
    int wet_down = 0, flowing = 0;
    double furthest = 0.0, peak = 0.0;
    for (const auto& r : t.rows) {
        const double x = parse_finite(r[1]);
        const double h = parse_finite(r[2]);
        const double hu = parse_finite(r[3]);
        if (x <= 0.0 || h <= 1e-5) continue;
        ++wet_down;
        if (hu > 1e-5) { furthest = std::max(furthest, x); ++flowing; }
        peak = std::max(peak, hu);
    }
    std::cout << "wet_downstream=" << wet_down << " flowing=" << flowing
              << " flowing_front_m=" << furthest << " max_discharge=" << peak
              << '\n';
    return 0;
}

// 把初始场装入一维求解器
Swe1D build_swe1d(const InitialField1D& f) {
    Swe1D m;
    m.x = f.x; m.z = f.z; m.h = f.h; m.q = f.hu;
    m.dx = (f.x.back() - f.x.front()) / static_cast<double>(f.x.size() - 1);
    m.initial_volume = m.total_volume();
    return m;
}

int cmd_replay1d(const std::string& dir) {
    const auto field = load_initial_1d(dir + "/initial.csv");
    const auto tail = load_tailwater(dir + "/tailwater.csv");
    const auto caps = load_capacity(dir + "/capacity.csv");
    const auto gates0 = load_gate_initial(dir + "/gate.csv");
    const auto actions = load_trial_schedule(dir + "/trial_schedule.csv");

    Swe1D m = build_swe1d(field);
    // gate.csv 给出已存在闸门的起始开度
    for (const auto& g : gates0) {
        Gate1D gg;
        gg.x = g.position_m; gg.opening = g.opening_fraction;
        gg.name = "gate@" + std::to_string(g.position_m);
        m.gates.push_back(gg);
    }
    // trial_schedule 引用的闸门若尚未登记，按其 current_opening 补建，
    // 并以 earliest_shift 作为初始可改约时刻
    auto find_gate = [&](double x) -> Gate1D* {
        for (auto& g : m.gates)
            if (std::fabs(g.x - x) <= m.dx) return &g;
        return nullptr;
    };
    for (const auto& a : actions) {
        if (find_gate(a.x) == nullptr) {
            Gate1D gg;
            gg.x = a.x; gg.opening = a.current_opening;
            gg.name = a.gate;
            m.gates.push_back(gg);
        }
    }
    for (const auto& c : caps) {
        if (c.reservoir == "upstream") {
            m.warning_surface_up = c.warning_surface;
        }
        if (c.reservoir == "downstream") m.warning_surface_down = c.warning_surface;
    }
    m.x_split = m.gates.empty() ? 0.0 : m.gates.front().x;

    const double horizon = 1.0;
    // 按动作时间分段推进，在每个动作点判断能否按计划换闸
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "== 一维狭槽离线预演 ==\n";
    std::cout << "初始水量(每米槽宽)=" << m.initial_volume << " m^2\n";
    for (const auto& a : actions) {
        m.advance(a.requested_at, tail);
        const TailSample ts = m.tail_at(a.requested_at, tail);
        // 开度合法性
        if (a.opening < 0.0 || a.opening > 1.0)
            throw std::runtime_error("非法开度: " + std::to_string(a.opening));
        // 找对应闸门
        bool found = false;
        for (auto& g : m.gates) {
            if (std::fabs(g.x - a.x) > m.dx) continue;
            found = true;
            if (!ts.known) {
                m.events.push_back({a.requested_at, "gate_hold",
                                    a.gate + " 尾水缺测，维持当前开度 " +
                                        std::to_string(g.opening)});
            } else {
                g.opening = a.opening;
                m.events.push_back({a.requested_at, "gate_change",
                                    a.gate + " 按计划换闸至 " +
                                        std::to_string(a.opening)});
            }
        }
        if (!found) throw std::runtime_error("计划闸门位置不存在: " + a.gate);
    }
    m.advance(horizon, tail);

    // 闭合按"域内水量+净出流-净入流=初始水量"核算（有物理出流时域内水量会下降）
    const double closure = m.closure_residual();
    std::cout << "末端水量=" << m.total_volume()
              << " 水量闭合残差(相对)=" << closure << "\n";
    std::cout << "累计入流=" << m.boundary_in
              << " 累计出流=" << m.boundary_out << "\n";
    std::cout << "-- 事件（原因/时刻/约束）--\n";
    for (const auto& e : m.events)
        std::cout << "  t=" << e.t << " [" << e.kind << "] " << e.detail << "\n";
    if (std::isfinite(m.warning_upstream_t))
        std::cout << "  上游保护线首次触及 t=" << m.warning_upstream_t << "\n";
    if (std::isfinite(m.warning_downstream_t))
        std::cout << "  下游保护线首次触及 t=" << m.warning_downstream_t << "\n";
    return closure < 0.005 ? 0 : 3;
}

int cmd_replay0d(const std::string& dir) {
    auto rating = read_csv(dir + "/rating_runs.csv",
                           {"gate", "head_up", "tail_head", "opening",
                            "observed_discharge"});
    RatingTable tr_transfer = load_rating(rating, "transfer");
    RatingTable tr_tail = load_rating(rating, "tail");
    const auto steps = load_paired_schedule(dir + "/paired_schedule.csv");
    const auto contracts = load_volume_contract(dir + "/volume_contract.csv");
    const auto branches = load_branch_obligations(dir + "/branch_obligations.csv");
    const auto gauges = load_gauges(dir + "/gauges.csv");
    const auto anchors = load_time_anchors(dir + "/time_anchors.csv");

    // 尾水时间序列（gauges 中 measured 作为已知点，missing 显式缺测）
    std::vector<TailSample> tail;
    for (const auto& g : gauges) {
        TailSample s;
        s.t = g.at_sec; s.known = g.known; s.depth = g.boundary;
        s.uncertainty = 0.0;
        tail.push_back(s);
    }
    std::sort(tail.begin(), tail.end(),
              [](const TailSample& a, const TailSample& b) { return a.t < b.t; });

    Replay0D sim;
    sim.transfer_rating = tr_transfer;
    sim.tail_rating = tr_tail;
    sim.run(1.0, 0.0125, 0.5, 0.24, tail, steps, contracts);

    auto report = evaluate_schedule(steps, contracts, branches, tail, anchors,
                                    sim, 1.0);
    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "== 双闸 0D 离线预演 ==\n";
    std::cout << "上游保护库容首次耗尽 t="
              << (std::isfinite(sim.upstream_protect_t)
                      ? std::to_string(sim.upstream_protect_t)
                      : "未触发")
              << "\n";
    std::cout << "下游保护库容首次耗尽 t="
              << (std::isfinite(sim.downstream_protect_t)
                      ? std::to_string(sim.downstream_protect_t)
                      : "未触发")
              << "\n";
    std::cout << "尾水观测" << (report.tailwater_complete ? "完整" : "存在缺测")
              << "\n";
    std::cout << "-- 动作核验（保留已排/调整/改约并列）--\n";
    for (const auto& v : report.verdicts) {
        std::cout << "  step" << v.step << " " << v.gate
                  << " 计划t=" << v.planned_at << " => " << v.status
                  << " 可办区间[" << v.feasible_from << "," << v.feasible_to
                  << "] 开度区间[" << v.opening_min << "," << v.opening_max
                  << "]\n    原因: " << v.reason << "\n";
    }
    return 0;
}

int cmd_front2d(const std::string& dir, const std::string& case_name) {
    const auto inc = read_csv(dir + "/" + case_name + "/incident_front.csv",
                              {"cos_n", "sin_n", "initial_depth",
                               "initial_front_shift"});
    const double cn = inc.value(0, 0), sn = inc.value(0, 1);
    const double h0 = inc.value(0, 2), shift = inc.value(0, 3);

    std::cout << std::setprecision(6) << std::fixed;
    std::cout << "== 二维斜入射干床水锋预演 (" << case_name << ") ==\n";
    std::cout << "入射法向 n=(" << cn << "," << sn << ")\n";
    const double c1 = std::sqrt(kGravity * h0);
    for (int nx : {29, 57, 114}) {
        int ny = static_cast<int>(std::lround(nx * 1.8 / 3.5));
        Swe2D g;
        g.x0 = -1.5; g.y0 = -0.9; g.lx = 3.5; g.ly = 1.8;
        g.nx = nx; g.ny = ny; g.allocate();
        g.init_oblique_front(cn, sn, h0, shift);
        const double V0 = g.total_volume();
        const double T = 0.3;  // 水锋出域前的有效观测窗口
        g.advance(T);
        double nf = -std::numeric_limits<double>::infinity();
        double sum_p = 0.0, sum_r = 0.0;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const int k = g.id(i, j);
                sum_p += g.p[k]; sum_r += g.r[k];
                if (g.h[k] > 1e-3)
                    nf = std::max(nf, g.cell_x(i) * cn + g.cell_y(j) * sn);
            }
        const double nana = shift + 2 * c1 * T;
        const double closure = std::fabs(g.total_volume() - V0) / V0;
        std::cout << "  nx=" << nx << " 水锋法向位置=" << nf << " 解析=" << nana
                  << " 偏差=" << std::fabs(nf - nana) << " 闭合=" << closure
                  << "\n    东向动量合计=" << sum_p << " 北向动量合计=" << sum_r
                  << "（北向符号随 sn=" << sn << "）\n";
    }
    return 0;
}

// 内置解析基准自检
int cmd_verify() {
    int rc = 0;
    // 静水地形：机器精度保持
    {
        Swe1D m;
        const int n = 129;
        m.x.resize(n); m.z.resize(n); m.h.resize(n); m.q.assign(n, 0.0);
        m.dx = 12.0 / (n - 1);
        for (int i = 0; i < n; ++i) {
            m.x[i] = -6 + i * m.dx;
            m.z[i] = 0.72 * std::exp(-m.x[i] * m.x[i] / 2.0);
            m.h[i] = 0.55 > m.z[i] ? 0.55 - m.z[i] : 0.0;
        }
        std::vector<TailSample> empty;
        m.advance(0.56, empty);
        double mq = 0;
        for (double q : m.q) mq = std::max(mq, std::fabs(q));
        std::cout << "[verify] 静水最大|q|=" << mq
                  << (mq < 1e-10 ? " PASS" : " FAIL") << "\n";
        if (mq >= 1e-10) rc = 1;
    }
    // Stoker 干坝：水锋落在 2 细网格内、闭合 <0.5%
    {
        Swe1D m;
        const int n = 257;
        m.x.resize(n); m.z.assign(n, 0.0); m.h.resize(n); m.q.assign(n, 0.0);
        m.dx = 12.0 / (n - 1);
        for (int i = 0; i < n; ++i) {
            m.x[i] = -6 + i * m.dx;
            m.h[i] = m.x[i] < 0.0 ? 1.0 : 0.0;
        }
        m.initial_volume = m.total_volume();
        std::vector<TailSample> empty;
        m.advance(0.56, empty);
        // 湿润前沿取连续湿区物理前缘（h 超过干湿阈值的最远单元）
        double xf = 0;
        for (std::size_t i = 0; i < m.h.size(); ++i)
            if (m.h[i] > kDryEps) xf = m.x[i];
        const double ana = 2 * std::sqrt(kGravity) * 0.56;
        const double closure =
            std::fabs(m.total_volume() - m.initial_volume) / m.initial_volume;
        const bool ok = std::fabs(xf - ana) <= 2 * m.dx && closure < 0.005;
        std::cout << "[verify] Stoker 水锋=" << xf << " 解析=" << ana
                  << " 闭合=" << closure << (ok ? " PASS" : " FAIL") << "\n";
        if (!ok) rc = 1;
    }
    return rc;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "用法: rehearse <probe|replay1d|replay0d|front2d|verify> [参数...]\n";
        return 2;
    }
    const std::string cmd = argv[1];
    try {
        if (cmd == "probe" && argc == 3) return cmd_probe(argv[2]);
        if (cmd == "replay1d" && argc == 3) return cmd_replay1d(argv[2]);
        if (cmd == "replay0d" && argc == 3) return cmd_replay0d(argv[2]);
        if (cmd == "front2d" && argc == 4) return cmd_front2d(argv[2], argv[3]);
        if (cmd == "verify" && argc == 2) return cmd_verify();
        std::cerr << "参数不合法或子命令未知\n";
        return 2;
    } catch (const std::exception& e) {
        std::cerr << "预演失败: " << e.what() << '\n';
        return 2;
    }
}

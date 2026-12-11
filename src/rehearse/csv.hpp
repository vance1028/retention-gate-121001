// CSV 读取与基础数值工具。所有外部记录均为不可信数据，
// 解析失败一律抛出 std::runtime_error，由调用方转成受控的非零退出。
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace rehearse {

constexpr double kGravity = 9.81;
constexpr double kDryEps = 1.0e-6;   // 干湿判定阈值（m），低于该水深视为干床
constexpr double kWetEps = 1.0e-4;   // 干锋过渡层厚度（m），其内动量随水深衰减

// minmod 斜率限制器，1D/2D MUSCL 共用
inline double minmod(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    return std::copysign(std::min(std::fabs(a), std::fabs(b)), a);
}

inline std::vector<std::string> split_csv(const std::string& line) {
    std::vector<std::string> out;
    std::string cell;
    std::istringstream row(line);
    while (std::getline(row, cell, ',')) out.push_back(cell);
    return out;
}

// 严格解析有限实数；空串或含残余字符均判为非法。
inline double parse_finite(const std::string& token) {
    if (token.empty()) throw std::runtime_error("观测值为空却被当作数值读取");
    std::size_t used = 0;
    double value;
    try {
        value = std::stod(token, &used);
    } catch (...) {
        throw std::runtime_error("观测值不合法: " + token);
    }
    if (used != token.size() || !std::isfinite(value))
        throw std::runtime_error("观测值不合法: " + token);
    return value;
}

// 可选数值：空字段表示缺测（返回 false），缺测不等于零水位。
inline bool parse_optional(const std::string& token, double& value) {
    if (token.empty()) return false;
    value = parse_finite(token);
    return true;
}

struct CsvTable {
    std::vector<std::string> header;
    std::vector<std::vector<std::string>> rows;

    std::size_t column(const std::string& name) const {
        for (std::size_t i = 0; i < header.size(); ++i)
            if (header[i] == name) return i;
        throw std::runtime_error("CSV 缺少列: " + name);
    }
    double value(std::size_t row, std::size_t col) const {
        return parse_finite(rows[row][col]);
    }
};

inline CsvTable read_csv(const std::string& path,
                         const std::vector<std::string>& expect_header) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("无法打开输入文件: " + path);
    CsvTable table;
    std::string line;
    if (!std::getline(file, line)) throw std::runtime_error("输入文件为空: " + path);
    // 去掉可能的 BOM 与行尾回车
    if (!line.empty() && line.front() == '\xef') line.erase(0, 3);
    if (!line.empty() && line.back() == '\r') line.pop_back();
    table.header = split_csv(line);
    if (table.header != expect_header) {
        std::ostringstream oss;
        oss << "表头不匹配 (" << path << ")";
        throw std::runtime_error(oss.str());
    }
    while (std::getline(file, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        auto cells = split_csv(line);
        if (cells.size() != table.header.size())
            throw std::runtime_error("CSV 列数不合法: " + path);
        table.rows.push_back(std::move(cells));
    }
    return table;
}

}  // namespace rehearse

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

std::vector<double> read_row(const std::string& text, std::size_t width) {
    std::vector<double> values;
    std::istringstream row(text);
    std::string column;
    while (std::getline(row, column, ',')) {
        std::size_t consumed = 0;
        const double value = std::stod(column, &consumed);
        if (consumed != column.size() || !std::isfinite(value)) {
            throw std::runtime_error("观测值不合法");
        }
        values.push_back(value);
    }
    if (values.size() != width) {
        throw std::runtime_error("观测列数不合法");
    }
    return values;
}

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "请指定一份参考场文件。\n";
        return 2;
    }
    try {
        std::ifstream file(argv[1]);
        std::string line;
        if (!std::getline(file, line) || line != "t,x,h,hu") {
            throw std::runtime_error("参考场表头不匹配");
        }
        std::cout << std::setprecision(10);

        double furthest = 0, peak_discharge = 0;
        int wet_downstream = 0, flowing = 0;
        while (std::getline(file, line)) {
            const auto value = read_row(line, 4);
            if (value[2] < 0) throw std::runtime_error("参考水深为负");
            if (value[1] <= 0 || value[2] <= 1e-5) continue;
            ++wet_downstream;
            if (value[3] > 1e-5) { furthest = std::max(furthest, value[1]); ++flowing; }
            peak_discharge = std::max(peak_discharge, value[3]);
        }
        std::cout << "wet_downstream=" << wet_downstream << " flowing=" << flowing
                  << " flowing_front_m=" << furthest << " max_discharge=" << peak_discharge << '\n';

    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}

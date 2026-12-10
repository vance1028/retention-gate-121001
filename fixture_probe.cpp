#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "请提供一份观测对照文件。\n";
        return 2;
    }
    std::ifstream file(argv[1]);
    std::string line;
    if (!std::getline(file, line) || line != "observation,value") {
        std::cerr << "观测对照文件表头无效。\n";
        return 2;
    }
    int count = 0;
    std::cout << std::setprecision(10);
    while (std::getline(file, line)) {
        std::istringstream row(line);
        std::string label;
        double value;
        if (!std::getline(row, label, ',') || label.empty() || !(row >> value)
            || !std::isfinite(value)) {
            std::cerr << "观测值无法读取。\n";
            return 2;
        }
        std::cout << label << "=" << value << '\n';
        ++count;
    }
    return count >= 2 ? 0 : 2;
}

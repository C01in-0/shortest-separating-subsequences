#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

// Each record is byte-aligned: b source bits, then 3b target bits.
// For every requested budget emit min(F,3b), a bounded lower estimate of F.
int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "usage: sample_blocks data.bin blocklength budget ...\n";
        return 1;
    }
    const int b = std::stoi(argv[2]);
    const int n = 3 * b;
    std::vector<int> budgets;
    for (int i = 3; i < argc; ++i) budgets.push_back(std::stoi(argv[i]));
    std::sort(budgets.begin(), budgets.end());
    if (b <= 0 || budgets.front() < 0 || budgets.back() > b) return 1;
    const int cap = budgets.back();
    std::ifstream input(argv[1], std::ios::binary);
    if (!input) throw std::runtime_error("cannot open data");
    std::vector<unsigned char> bits((4 * b + 7) / 8);
    auto bit = [&](int i) { return (bits[i / 8] >> (i % 8)) & 1; };
    std::vector<int> next[2] = {std::vector<int>(n + 1), std::vector<int>(n + 1)};
    std::vector<int> endpoint(cap + 1);
    while (input.read(reinterpret_cast<char*>(bits.data()), bits.size())) {
        next[0][n] = next[1][n] = n;
        for (int i = n - 1; i >= 0; --i) {
            const int letter = bit(b + i);
            next[letter][i] = i + 1;
            next[1 - letter][i] = next[1 - letter][i + 1];
        }
        std::fill(endpoint.begin(), endpoint.end(), 0);
        for (int i = 0; i < b; ++i) {
            const auto& matches = next[bit(i)];
            for (int k = std::min(i + 1, cap); k > 0; --k)
                endpoint[k] = std::max(endpoint[k], matches[endpoint[k - 1]]);
        }
        for (int k : budgets) std::cout << endpoint[k] << ' ';
        std::cout << '\n';
    }
    if (input.gcount() != 0) throw std::runtime_error("incomplete final record");
}

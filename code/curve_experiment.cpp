#include <algorithm>
#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <random>
#include <string>
#include <vector>

// Two independently fair words. Record the minimal source prefix for each
// separator length, using its excess over the ambient shortest absent length.
struct Steps { int next[2]; };

static std::vector<Steps> successors(const std::string& word) {
    int size = static_cast<int>(word.size());
    std::vector<Steps> table(size + 2, Steps{{size + 1, size + 1}});
    for (int j = size - 1; j >= 0; --j) {
        table[j] = table[j + 1];
        table[j].next[word[j] - '0'] = j + 1;
    }
    return table;
}

struct Observation {
    int ambient, first_impossible;
    std::vector<int> source_by_excess;
};

static Observation profile(const std::string& source, const std::string& target) {
    const int n = static_cast<int>(target.size());
    const int m = static_cast<int>(source.size());
    const int inf = m + 1;
    const auto s = successors(source), t = successors(target);
    std::vector<int> h(n + 2, 0);
    for (int j = n; j >= 0; --j)
        h[j] = 1 + std::min(h[t[j].next[0]], h[t[j].next[1]]);
    int j = 0, first = 0;
    while (j <= n && first < m) j = t[j].next[source[first++] - '0'];
    if (j <= n) return {h[0], inf, {}};

    std::vector<int> layer(n + 2, inf), following(n + 2, inf), endpoints;
    layer[0] = 0;
    int best = inf;
    for (int excess = 0; best > first; ++excess) {
        if (h[0] + excess > first) std::abort();
        for (int pos = 0; pos <= n; ++pos) {
            const int start = layer[pos];
            if (start >= best) continue;
            for (int bit = 0; bit < 2; ++bit) {
                const int after = t[pos].next[bit];
                int& dest = (h[after] == h[pos] ? following : layer)[after];
                dest = std::min(dest, s[start].next[bit]);
            }
        }
        best = std::min(best, layer[n + 1]);
        endpoints.push_back(best);
        layer.swap(following);
        std::fill(following.begin(), following.end(), inf);
    }
    return {h[0], first, endpoints};
}

static std::string draw(int n, std::mt19937_64& engine) {
    std::string result(n, '0');
    std::uint64_t bits = 0;
    for (int i = 0; i < n; ++i) {
        if (i % 64 == 0) bits = engine();
        result[i] += (bits >> (i % 64)) & 1U;
    }
    return result;
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "batch") {
        std::string source, target;
        while (std::getline(std::cin, source) && std::getline(std::cin, target)) {
            const auto r = profile(source, target);
            std::cout << r.ambient << ' ' << r.first_impossible;
            for (int value : r.source_by_excess) std::cout << ' ' << value;
            std::cout << '\n';
        }
        return 0;
    }
    if (argc == 4 && std::string(argv[1]) == "pair") {
        auto r = profile(argv[2], argv[3]);
        std::cout << r.ambient << ' ' << r.first_impossible;
        for (int value : r.source_by_excess) std::cout << ' ' << value;
        std::cout << '\n';
        return 0;
    }
    if (argc != 4) return 2;
    int n = std::stoi(argv[1]), repetitions = std::stoi(argv[2]);
    std::mt19937_64 engine(std::stoull(argv[3]));
    std::cout << "N,rep,Hplus1,first_separating_prefix,excess,min_source\n";
    for (int i = 0; i < repetitions; ++i) {
        auto target = draw(n, engine);
        auto source = draw(n + 1, engine);
        auto result = profile(source, target);
        for (int e = 0; e < static_cast<int>(result.source_by_excess.size()); ++e)
            std::cout << n << ',' << i << ',' << result.ambient << ','
                      << result.first_impossible << ',' << e << ','
                      << result.source_by_excess[e] << '\n';
    }
}

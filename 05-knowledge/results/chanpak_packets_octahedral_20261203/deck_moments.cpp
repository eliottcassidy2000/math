// Enumerate octahedral summand multisets by height and sum of squares.
// Print only the multisets sharing both moments, followed by the counts.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <set>
#include <vector>

using Integer = std::uint64_t;
constexpr int bound = 100000;
constexpr int width = 1000;

class Search {
    std::vector<int> terms{0};
    std::array<int, 7> weights{};
    std::vector<Integer> keys;
    std::set<Integer> repeated;
    int low = 0;
    int high = 0;

    void enumerate(int depth, int first, int sum, Integer squares, bool replay) {
        int remaining = 7 - depth;
        if (remaining == 1) {
            auto first_feasible = std::lower_bound(terms.begin() + first, terms.end(), low - sum);
            first = static_cast<int>(first_feasible - terms.begin());
        }
        for (int j = first; j < static_cast<int>(terms.size()); ++j) {
            int weight = terms[j];
            if (sum + remaining * weight > high) break;
            weights[depth] = weight;
            auto next_squares = squares + Integer(weight) * weight;
            if (remaining > 1) {
                enumerate(depth + 1, j, sum + weight, next_squares, replay);
                continue;
            }
            auto key = next_squares * width + (sum + weight - low);
            if (!replay) {
                keys.push_back(key);
            } else if (repeated.count(key)) {
                std::cout << sum + weight << " " << next_squares;
                for (int w : weights) std::cout << " " << w;
                std::cout << "\n";
            }
        }
    }

public:
    void run() {
        for (int j = 1; ; ++j) {
            int value = (2*j*j*j+j)/3;
            if (value > bound) break;
            terms.push_back(value);
        }
        Integer total = 0;
        for (low = 0; low <= bound; low += width) {
            high = std::min(bound, low + width - 1);
            keys.clear();
            repeated.clear();
            enumerate(0, 0, 0, 0, false);
            total += keys.size();
            std::sort(keys.begin(), keys.end());
            for (std::size_t i = 1; i < keys.size(); ++i) {
                if (keys[i] == keys[i-1]) repeated.insert(keys[i]);
            }
            if (!repeated.empty()) enumerate(0, 0, 0, 0, true);
        }
        std::cout << total << "\n";
    }
};

int main() {
    Search search;
    search.run();
}

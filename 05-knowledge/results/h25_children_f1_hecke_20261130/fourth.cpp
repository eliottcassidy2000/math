// Exhaust all eight-vertex completions with the ten old switch arcs fixed
// and the remaining eleven old comparisons and seven new comparisons free.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>

int main() {
    constexpr int base = 278;
    const std::array<int, 3> switches{1310740, 4099, 33536};
    const int locked = switches[0] | switches[1] | switches[2];
    int old_bit[8][8]{}, free_bit[8][8]{};
    int edge_count = 0, free_count = 0;
    for (int i = 0; i < 7; ++i)
        for (int j = i+1; j < 7; ++j)
            old_bit[i][j] = old_bit[j][i] = 1 << edge_count++;
    for (int i = 0; i < 8; ++i)
        for (int j = i+1; j < 8; ++j)
            if (!(locked & old_bit[i][j]))
                free_bit[i][j] = free_bit[j][i] = 1 << free_count++;
    assert(free_count == 18);
    const int universe = 1 << free_count;
    std::vector<int> matches(universe);
    for (int d = 0; d < 8; ++d) {
        int corner = base;
        for (int k = 0; k < 3; ++k)
            if (d & (1 << k)) corner ^= switches[k];
        std::vector<int> heights(universe);
        std::array<int, 8> order{0,1,2,3,4,5,6,7};
        do {
            int used = 0, ones = 0;
            bool compatible = true;
            for (int j = 1; j < 8; ++j) {
                int x = order[j-1], y = order[j];
                if (old_bit[x][y] & locked) {
                    if (bool(old_bit[x][y] & corner) != (x < y)) {
                        compatible = false;
                        break;
                    }
                } else {
                    used |= free_bit[x][y];
                    if (x < y) ones |= free_bit[x][y];
                }
            }
            if (!compatible) continue;
            int spare = (universe - 1) ^ used;
            for (int s = spare; ; s = (s-1) & spare) {
                ++heights[ones | s];
                if (!s) break;
            }
        } while (std::next_permutation(order.begin(), order.end()));
        for (int assignment = 0; assignment < universe; ++assignment)
            if (heights[assignment] == 41 + 2*d) ++matches[assignment];
    }
    std::array<int, 9> histogram{};
    for (int m : matches) ++histogram[m];
    const std::array<int, 9> expected{259542,2522,80,0,0,0,0,0,0};
    assert(histogram == expected);
    for (int n : histogram) std::cout << n << ' ';
    std::cout << '\n';
}

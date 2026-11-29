// Continue the coupled return-sign construction with full 56-sheet strip translations.
#include <algorithm>
#include <array>
#include <fstream>
#include <string>
#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>

constexpr int size = 57, group = 56;
using Board = std::array<std::array<int, size>, size>;

int plus_table[group][group], inverse_voltage[group];

int cycle_count(const Board& v, int length) {
    int total = 0;
    for (int i = 0; i < size; ++i) {
        for (int j = i + 1; j < size; ++j) {
            for (int k = i + 1; k < size; ++k) {
                if (k == j) continue;
                const int first = plus_table[v[i][j]][v[j][k]];
                if (length == 3) {
                    total += j < k && first == v[i][k];
                } else {
                    for (int l = j + 1; l < size; ++l)
                        if (l != k) total += plus_table[first][v[k][l]] == v[i][l];
                }
            }
        }
    }
    return total;
}

int main(int argc, char **argv) {
    for (int a = 0; a < group; ++a) {
        inverse_voltage[a] = 2*((28-a/2)%28)+(a&1);
        for (int b = 0; b < group; ++b)
            plus_table[a][b] = 2*((a/2+b/2)%28)+((a^b)&1);
    }
    Board v{};
    for (int i=0; i<size; ++i) for (int j=i+1; j<size; ++j) {
        if (!(std::cin >> v[i][j]) || v[i][j]<0 || v[i][j]>=group) return 1;
        v[j][i] = inverse_voltage[v[i][j]];
    }
    int squares = cycle_count(v, 4), trades = 0;
    assert(!cycle_count(v, 3));
    for (int pass=0;; ++pass) {
        int changes = 0;
        for (int i=0; i<size; ++i) for (int j=i+1; j<size; ++j) {
            bool triangle[group] = {};
            int cost[group] = {};
            for (int k=0; k<size; ++k) if (k!=i && k!=j) {
                triangle[plus_table[v[i][k]][v[k][j]]] = true;
                for (int l=0; l<size; ++l) if (l!=i && l!=j && l!=k) {
                    int price = plus_table[plus_table[v[i][k]][v[k][l]]][v[l][j]];
                    ++cost[price];
                }
            }
            int old = v[i][j], best = old;
            assert(!triangle[old]);
            for (int w=0; w<group; ++w)
                if (!triangle[w] && cost[w]<cost[best]) best=w;
            if (best!=old) {
                v[i][j]=best;
                v[j][i]=inverse_voltage[best];
                squares += cost[best]-cost[old];
                ++changes;
            }
        }
        trades += changes;
        assert(!cycle_count(v, 3) && squares==cycle_count(v, 4));
        std::cout << pass+1 << " " << changes << " " << squares*group << "\n";
        if (!changes) break;
    }
    std::cout << "Accepted trades " << trades << "\n";
    if (argc == 3 && std::string(argv[1]) == "--board") {
        std::ofstream file(argv[2]);
        if (!file) return 1;
        for (int i = 0; i < size; ++i) for (int j = i+1; j < size; ++j)
            for (int x = 0; x < group; ++x)
                file << plus_table[x][v[i][j]] << (x+1 == group ? '\n' : ' ');
    }
}

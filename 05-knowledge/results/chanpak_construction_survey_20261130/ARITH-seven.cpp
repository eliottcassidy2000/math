// Append this driver to the helper prefix of the archived ports.cpp, following
// the command in ARITH-phase.md. It uses that evaluator's Graph and paths.
#include <algorithm>
#include <map>
#include <utility>

using Profile = std::array<int, 4>;

struct ArcPermutation {
    unsigned reversed = 0;
    std::array<unsigned, 21> moved{};
};

static std::vector<unsigned> orbit_representatives(int entry) {
    const unsigned size = 1U << 21;
    std::vector<unsigned> canonical(size, size);
    int index[7][7], next = 0;
    for (int i = 0; i < 7; ++i)
        for (int j = i + 1; j < 7; ++j)
            index[i][j] = index[j][i] = next++;

    // With equal contacts fix 0. With distinct contacts fix 0 and 1.
    std::array<int, 7> perm{0, 1, 2, 3, 4, 5, 6};
    std::vector<ArcPermutation> actions;
    do {
        ArcPermutation action;
        for (int i = 0; i < 7; ++i)
            for (int j = i + 1; j < 7; ++j) {
                unsigned moved = 1U << index[perm[i]][perm[j]];
                action.moved[index[i][j]] = moved;
                if (perm[i] > perm[j]) action.reversed |= moved;
            }
        actions.push_back(action);
    } while (std::next_permutation(perm.begin() + entry + 1, perm.end()));

    for (unsigned mask = 0; mask < size; ++mask) {
        if (canonical[mask] != size) continue;
        for (const auto& action : actions) {
            unsigned result = action.reversed;
            for (auto bits = mask; bits; bits &= bits - 1)
                result ^= action.moved[__builtin_ctz(bits)];
            canonical[result] = mask;
        }
    }
    return canonical;
}

static Profile profile(unsigned mask, int entry) {
    auto core = core_rows(7, mask);
    int h = paths(with_ports(core, entry, 1, 1), false);
    int l = paths(with_ports(core, entry, 2, 1), false);
    int r = paths(with_ports(core, entry, 1, 2), false);
    int d = paths(with_ports(core, entry, 2, 2), false);
    return {h, (l-h)/2, (r-h)/2, (d-l-r+h)/4};
}

int main() {
    for (int entry = 0; entry <= 1; ++entry) {
        auto canonical = orbit_representatives(entry);
        std::map<unsigned, Profile> rows;
        for (unsigned mask = 0; mask < canonical.size(); ++mask)
            if (mask == canonical[mask]) rows[mask] = profile(mask, entry);

        using Edge = std::pair<Profile, Profile>;
        std::map<Edge, std::pair<unsigned, int>> edges;
        for (const auto& item : rows)
            for (int bit = 0; bit < 21; ++bit) {
                auto neighbor = canonical[item.first ^ (1U << bit)];
                edges.emplace(Edge(item.second, rows.at(neighbor)),
                              std::make_pair(item.first, bit));
            }
        std::cerr << "entry " << entry << ", orbits " << rows.size()
                  << ", profile edges " << edges.size() << "\n";
        for (const auto& item : edges) {
            std::cout << item.second.first << " " << entry << " " << item.second.second;
            for (int value : item.first.first) std::cout << " " << value;
            for (int value : item.first.second) std::cout << " " << value;
            std::cout << "\n";
        }
    }
}

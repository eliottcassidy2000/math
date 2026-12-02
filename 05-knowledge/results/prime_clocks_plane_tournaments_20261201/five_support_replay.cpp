// Enumerate five-parent dilation orbits and obstruct their quadratic moment.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using Parents = std::array<int, 5>;
using Point = std::array<int, 4>;
using Row = std::array<int, 15>;

template <int P> class Census {
    static constexpr int h = P / 2;
    std::array<int, P> inverse{};
    std::array<int, h> label{};
    std::array<std::array<int, h>, h> carry{};
    std::array<std::array<int, h>, h> square{};
    std::vector<unsigned char> eligible_quads;
    std::int64_t orbits = 0, eligible = 0, quadratic = 0, survivors = 0;

    static int sign(int v) { return std::min(v, P - v); }

    // Positive exponents in a quartet translated to contain exponent zero.
    int key(int a, int b, int c) const { return (a * h + b) * h + c; }

    bool eligible_projection(int a, int b, int c, int d) const {
        if constexpr (h <= 120)
            return true;
        return eligible_quads[key(a, b, c)] || eligible_quads[key(a, b, d)] ||
               eligible_quads[key(a, c, d)] || eligible_quads[key(b, c, d)] ||
               eligible_quads[key(b - a, c - a, d - a)];
    }

    void build_height_table() {
        if constexpr (h <= 120)
            return;
        eligible_quads.resize(h * h * h);
        using Bits = std::array<std::uint64_t, (h + 63) / 64>;
        std::vector<std::array<Bits, h>> masks;
        for (int q = 2; q <= h; ++q) {
            bool prime = true;
            for (int v = 2; v * v <= q; ++v)
                if (q % v == 0)
                    prime = false;
            if (!prime)
                continue;
            masks.emplace_back();
            for (int a = 0; a < h; ++a)
                for (int y = q; y <= h; y += q)
                    if (sign(label[a] * y % P) % q == 0)
                        masks.back()[a][(y - 1) / 64] |= std::uint64_t(1) << ((y - 1) % 64);
        }
        for (int a = 1; a < h; ++a)
            for (int b = a + 1; b < h; ++b)
                for (int c = b + 1; c < h; ++c) {
                    Bits invisible{};
                    for (const auto &mask : masks)
                        for (std::size_t k = 0; k < invisible.size(); ++k)
                            invisible[k] |= mask[a][k] & mask[b][k] & mask[c][k];
                    int height = h;
                    for (auto word : invisible)
                        height -= __builtin_popcountll(word);
                    eligible_quads[key(a, b, c)] = height <= 120;
                }
    }

    // Full rank at any set of ticks excludes a quadratic over F_P. Place
    // linear and pure quadratic coordinates first, keeping a fixed row layout.
    bool has_quadric(int a, int b, int c, int d) const {
        std::array<Row, 15> basis{};
        int rank = 0;
        for (int tick = 0; tick < h; ++tick) {
            // Interleave the two halves to avoid many early coincident rows.
            const int i = (tick % 2 == 0 ? tick / 2 : h - 1 - tick / 2);
            const int x = carry[a][i], y = carry[b][i], z = carry[c][i], w = carry[d][i];
            Row row{1,
                    x,
                    y,
                    z,
                    w,
                    square[a][i],
                    square[b][i],
                    square[c][i],
                    square[d][i],
                    x * y % P,
                    x * z % P,
                    x * w % P,
                    y * z % P,
                    y * w % P,
                    z * w % P};
            for (int j = 0; j < 15; ++j) {
                const int coefficient = row[j];
                if (coefficient == 0)
                    continue;
                if (basis[j][j] == 0) {
                    if (++rank == 15)
                        return false;
                    for (int k = j; k < 15; ++k)
                        basis[j][k] = row[k] * inverse[coefficient] % P;
                    break;
                }
                for (int k = j + 1; k < 15; ++k)
                    row[k] = (row[k] + (P - coefficient) * basis[j][k]) % P;
            }
        }
        return true;
    }

    bool passes_lines(int a, int b, int c, int d) const {
        std::set<Point> points;
        for (int i = 0; i < h; ++i)
            points.insert({carry[a][i], carry[b][i], carry[c][i], carry[d][i]});
        int singleton = -1;
        for (const auto &origin : points) {
            std::map<Point, int> directions;
            for (const auto &point : points) {
                if (point == origin)
                    continue;
                Point direction{};
                for (int i = 0; i < 4; ++i)
                    direction[i] = (P + point[i] - origin[i]) % P;
                int scale =
                    *std::find_if(direction.begin(), direction.end(), [](int x) { return x != 0; });
                for (int &x : direction)
                    x = x * inverse[scale] % P;
                ++directions[direction];
            }
            for (const auto &[direction, neighbors] : directions) {
                std::array<int, 5> slopes{0, direction[0], direction[1], direction[2],
                                          direction[3]};
                auto sorted = slopes;
                std::sort(sorted.begin(), sorted.end());
                int groups =
                    static_cast<int>(std::unique(sorted.begin(), sorted.end()) - sorted.begin());
                if (neighbors + 1 <= groups)
                    continue;
                if (groups >= 3)
                    return false;
                int unique = -1;
                for (int i = 0; i < 5; ++i)
                    if (std::count(slopes.begin(), slopes.end(), slopes[i]) == 1)
                        unique = i;
                if (unique < 0 || (singleton >= 0 && singleton != unique))
                    return false;
                singleton = unique;
            }
        }
        return true;
    }

    void print_survivor(Parents parents) const {
        Parents canonical{};
        canonical.fill(P);
        for (int unit : parents) {
            Parents normalized = parents;
            for (int &a : normalized)
                a = sign(a * inverse[unit] % P);
            std::sort(normalized.begin(), normalized.end());
            canonical = std::min(canonical, normalized);
        }
        std::cout << "survivor " << P;
        for (int i = 1; i < 5; ++i)
            std::cout << " " << canonical[i];
        std::cout << "\n";
    }

  public:
    Census() {
        inverse[1] = 1;
        for (int i = 2; i < P; ++i)
            inverse[i] = P - (P / i) * inverse[P % i] % P;
        for (int g = 2; g < P; ++g) {
            int order = 0, x = 1;
            do {
                label[order++] = x;
                x = sign(x * g % P);
            } while (x != 1);
            if (order == h)
                break;
        }
        for (int a = 0; a < h; ++a)
            for (int i = 0; i < h; ++i) {
                int v = label[a] * (i + 1);
                carry[a][i] = (P - (v + h) / P * inverse[v % P] % P) % P;
                square[a][i] = carry[a][i] * carry[a][i] % P;
            }
        build_height_table();
    }

    void run() {
        for (int a = 1; a < h; ++a)
            for (int b = a + 1; b < h; ++b)
                for (int c = b + 1; c < h; ++c) {
                    int low_gap = std::max({a, b - a, c - b});
                    int max_d = std::min(h - low_gap, (h + c) / 2);
                    for (int d = c + 1; d <= max_d; ++d) {
                        // Require the closing gap to be maximal. Break ties by the
                        // lexicographically first sequence of gaps after a maximal gap.
                        std::array<int, 5> gaps{a, b - a, c - b, d - c, h - d};
                        bool canonical = true;
                        for (int j = 0; j < 4; ++j)
                            if (gaps[j] == gaps[4]) {
                                auto rotated = gaps;
                                std::rotate(rotated.begin(), rotated.begin() + j + 1,
                                            rotated.end());
                                if (rotated < gaps)
                                    canonical = false;
                            }
                        if (!canonical)
                            continue;
                        ++orbits;
                        if (!eligible_projection(a, b, c, d))
                            continue;
                        ++eligible;
                        if (!has_quadric(a, b, c, d))
                            continue;
                        ++quadratic;
                        if (!passes_lines(a, b, c, d))
                            continue;
                        ++survivors;
                        print_survivor({1, label[a], label[b], label[c], label[d]});
                    }
                }
        const std::int64_t expected =
            ((std::int64_t)(h - 1) * (h - 2) * (h - 3) * (h - 4) / 24 + (h % 5 == 0 ? 4 : 0)) / 5;
        if (orbits != expected)
            throw std::runtime_error("orbit count disagrees with Burnside");
        std::cout << P << " orbits " << orbits << " height " << eligible << " quad " << quadratic
                  << " survivors " << survivors << std::endl;
    }
};

struct PrimeRun {
    int prime;
    void (*run)();
};

template <int P> constexpr PrimeRun entry() {
    return {P, [] { Census<P>().run(); }};
}

const std::array runs{
    entry<73>(),  entry<79>(),  entry<83>(),  entry<89>(),  entry<97>(),  entry<101>(),
    entry<103>(), entry<107>(), entry<109>(), entry<113>(), entry<127>(), entry<131>(),
    entry<137>(), entry<139>(), entry<149>(), entry<151>(), entry<157>(), entry<163>(),
    entry<167>(), entry<173>(), entry<179>(), entry<181>(), entry<191>(), entry<193>(),
    entry<197>(), entry<199>(), entry<211>(), entry<223>(), entry<227>(), entry<229>(),
    entry<233>(), entry<239>(), entry<241>(), entry<251>(), entry<257>(), entry<263>(),
    entry<269>(), entry<271>(), entry<277>(), entry<281>(), entry<283>(), entry<293>(),
    entry<307>(), entry<311>(), entry<313>(), entry<317>()};

int main(int argc, char **argv) {
    if (argc == 1 || (argc == 2 && std::string(argv[1]) == "all")) {
        for (const auto &test : runs)
            test.run();
        return 0;
    }
    for (int i = 1; i < argc; ++i) {
        int prime = std::stoi(argv[i]);
        auto selected = std::find_if(runs.begin(), runs.end(),
                                     [prime](const auto &test) { return test.prime == prime; });
        if (selected == runs.end())
            throw std::invalid_argument("expected a prime from 73 through 317");
        selected->run();
    }
}

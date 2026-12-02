// Four-parent carry quadrics and affine-line obstructions over F_p.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

using Parents = std::array<int, 4>;
using Point = std::array<int, 3>;
using Row = std::array<int, 10>;
using Counts = std::array<int, 3>;

class Field {
public:
    int p;
    std::vector<int> inverse;

    explicit Field(int prime) : p(prime), inverse(prime) {
        inverse[1] = 1;
        for (int x = 2; x < p; ++x) {
            inverse[x] = p - (p / x) * inverse[p % x] % p;
        }
    }

    int mod(int x) const {
        const int residue = x % p;
        return residue < 0 ? residue + p : residue;
    }

    int signed_value(int x) const {
        const int residue = mod(x);
        return std::min(residue, p - residue);
    }
};

bool is_canonical(const Parents& parents, const Field& field) {
    for (int a : parents) {
        Parents normalized;
        for (int i = 0; i < 4; ++i) {
            normalized[i] = field.signed_value(parents[i] * field.inverse[a]);
        }
        std::sort(normalized.begin(), normalized.end());
        if (normalized < parents) return false;
    }
    return true;
}

bool has_quadric(const std::set<Point>& points, const Field& field) {
    std::array<Row, 10> pivots{};
    int rank = 0;
    for (const auto& [x, y, z] : points) {
        Row row{1, x, y, z, x*x, y*y, z*z, x*y, x*z, y*z};
        for (int& entry : row) entry %= field.p;
        for (int i = 0; i < 10; ++i) {
            const int coefficient = row[i];
            if (coefficient == 0) continue;
            if (pivots[i][i] == 0) {
                for (int j = i; j < 10; ++j) {
                    pivots[i][j] = row[j] * field.inverse[coefficient] % field.p;
                }
                if (++rank == 10) return false;
                break;
            }
            for (int j = i; j < 10; ++j) {
                row[j] = field.mod(row[j] - coefficient * pivots[i][j]);
            }
        }
    }
    return true;
}

bool passes_line_test(const std::set<Point>& points, const Field& field) {
    for (const Point& origin : points) {
        std::map<Point, int> directions;
        for (const Point& point : points) {
            if (point == origin) continue;
            Point direction;
            for (int i = 0; i < 3; ++i) {
                direction[i] = field.mod(point[i] - origin[i]);
            }
            const int pivot = *std::find_if(direction.begin(), direction.end(),
                                            [](int x) { return x != 0; });
            for (int& value : direction) value = value * field.inverse[pivot] % field.p;
            ++directions[direction];
        }
        for (const auto& [direction, neighbors] : directions) {
            std::map<int, int> slopes{{0, 1}};  // The fixed first-parent coordinate.
            for (int value : direction) ++slopes[value];
            const int groups = static_cast<int>(slopes.size());
            if (neighbors + 1 <= groups) continue;
            if (groups >= 3) return false;
            if (groups == 2 && slopes.begin()->second == 2) return false;
        }
    }
    return true;
}

Counts census(int prime) {
    const Field field(prime);
    const int h = prime / 2;
    std::vector<std::vector<int>> carries(h + 1, std::vector<int>(h + 1));
    for (int a = 1; a <= h; ++a) {
        for (int t = 1; t <= h; ++t) {
            const int nearest = (a * t + h) / prime;
            carries[a][t] = field.mod(-nearest * field.inverse[a * t % prime]);
        }
    }
    Counts counts{};
    for (int a = 2; a <= h; ++a) {
        for (int b = a + 1; b <= h; ++b) {
            for (int c = b + 1; c <= h; ++c) {
                if (!is_canonical({1, a, b, c}, field)) continue;
                ++counts[0];
                std::set<Point> points;
                for (int t = 1; t <= h; ++t) {
                    points.insert({carries[a][t], carries[b][t], carries[c][t]});
                }
                if (!has_quadric(points, field)) continue;
                ++counts[1];
                if (passes_line_test(points, field)) ++counts[2];
            }
        }
    }
    return counts;
}

int main() {
    const std::map<int, Counts> checks{
        {11, {1, 1, 1}}, {67, {1240, 53, 0}}, {71, {1496, 62, 0}},
        {73, {1641, 58, 0}}, {79, {2109, 61, 0}}, {83, {2470, 65, 0}},
        {89, {3091, 67, 0}}
    };
    std::cout << "p parent-orbits quadric-survivors line-survivors\n";
    for (const auto& [p, expected] : checks) {
        const Counts counts = census(p);
        std::cout << p << ' ' << counts[0] << ' ' << counts[1] << ' ' << counts[2] << '\n';
        if (counts != expected) throw std::runtime_error("Incorrect four-parent census");
    }
}

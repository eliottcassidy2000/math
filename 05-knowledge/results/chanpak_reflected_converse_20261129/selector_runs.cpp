// Enumerate effective reflected flanks with a bounded number of maximal constant runs.
// Arithmetic modulo 2^64 suffices to reject a mismatch with twice the target.
#include <cmath>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>

using Word = std::uint64_t;
#ifdef NEAREST
using Scalar = double;
#else
using Scalar = Word;
#endif
using Vector = std::array<Scalar, 18>;
using Rows = std::array<Vector, 18>;

int index(int left, int middle, int right) {
    return (3*left + middle)*2 + right;
}

Vector forward(const Vector& v, int a, int b) {
    Vector w{};
    for (int l = 0; l < 3; ++l) for (int m = 0; m < 3; ++m) for (int r = 0; r < 2; ++r) {
        Scalar value = v[index(l,m,r)];
        w[index(1+a,m,r)] += value;
        if (m || a) w[index(l,1+b,r)] += value;
        if (r || b) w[index(l,m,1)] += value;
    }
    return w;
}

Vector backward(const Vector& v, int b) {
    Vector w{};
    for (int l = 0; l < 3; ++l) for (int m = 0; m < 3; ++m) for (int r = 0; r < 2; ++r) {
        Scalar value = v[index(1+b,m,r)];
        if (m || b) value += v[index(l,1+b,r)];
        if (r || b) value += v[index(l,m,1)];
        w[index(l,m,r)] = value;
    }
    return w;
}

Rows center() {
    Rows c{};
    const std::array<int, 4> a = {1,0,1,1}, b = {1,1,0,1};
    for (int i = 0; i < 18; ++i) {
        Vector x{}, y{};
        x[i] = y[i] = 1;
        for (int j = 0; j < 4; ++j) {
            x = forward(x, a[j], b[j]);
            y = forward(y, b[j], a[j]);
        }
        for (int j = 0; j < 18; ++j) c[i][j] = x[j] + y[j];
    }
    return c;
}

const Rows matrix = center();

Scalar twice_midpoint(const Vector& left, const Vector& right) {
    Scalar result = 0;
    for (int i = 0; i < 18; ++i) {
        Scalar partial = 0;
        for (int j = 0; j < 18; ++j) partial += matrix[i][j]*right[j];
        result += left[i]*partial;
    }
    return result;
}

constexpr int low_length = 36, high_length = 58;
constexpr Word target = Word(0) - (Word(1) << 61);
int max_runs;
std::array<Word, 59> totals{};
double nearest = 1.0;
int best = 0;
Word best_word = 0;
void explore(const Vector& left, const Vector& right, Word word, int n, int runs) {
    if (n >= low_length) {
        ++totals[runs];
#ifdef NEAREST
        const double actual = twice_midpoint(left,right);
        const double scaled = std::ldexp(actual, -122);
        const double relative = std::fabs(scaled - (1.0-std::ldexp(1.0,-61)));
        if (relative < nearest) { nearest = relative; best_word = word; }
#else
        Word diff = twice_midpoint(left,right) - target;
        int bits = diff ? __builtin_ctzll(diff) - 1 : 63; // midpoint bits after dividing by two
        if (bits > best) { best = bits; best_word = word; }
        if (!diff) std::cout << "candidate " << n << ' ' << word << '\n';
#endif
    }
    if (n == high_length) return;
    for (int b = 0; b <= 1; ++b) {
        int r = runs + (n == 0 || int(word & 1) != b);
        if ((n == 0 && !b) || r > max_runs) continue;
        explore(forward(left,b,b),backward(right,1-b),(word << 1) | b,n+1,r);
    }
}

int main(int argc, char** argv) {
    max_runs = argc == 2 ? std::atoi(argv[1]) : 6;
    if (max_runs < 1 || max_runs > high_length) return 1;
    Vector left{}, right{};
    left[0] = 1;
    for (int l = 0; l < 2; ++l) for (int m = 0; m < 2; ++m) for (int r = 0; r < 2; ++r)
        right[index(l,m,r)] = 1 + m;
    assert(twice_midpoint(left,right) == 28);
    assert(twice_midpoint(forward(left,1,1),backward(right,0)) == 520);
    explore(left,right,0,0,0);
    for (int r=1; r<=max_runs; ++r) std::cout << r << " runs: " << totals[r] << '\n';
#ifdef NEAREST
    std::cout << "estimated relative gap " << nearest << " word " << best_word << '\n';
#else
    std::cout << "best bits " << best << " word " << best_word << '\n';
#endif
}

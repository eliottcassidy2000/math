// Rule 30 from a single black cell. Output one byte (0/1) per time step.
// With bit j at position j-t, the left, center and right inputs shift by 2,1,0.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

using Word = std::uint64_t;
using Bytes = std::vector<unsigned char>;

static void step(const Word* __restrict x, Word* __restrict y, int lo, int hi) {
    for (int i = lo; i <= hi; ++i) {
        Word a = x[i], b = x[i - 1];
        y[i] = ((a << 2) | (b >> 62)) ^ (a | (a << 1) | (b >> 63));
    }
}

// Reversed Z-values count the equal terminal bits under each delay.
static void report(const Bytes& s, int n) {
    std::vector<int> z(n);
    int best = 0, p = 1, ones = s[0];
    for (int i = 1, left = 0, end = 0; i < n; ++i) {
        ones += s[i];
        if (i < end) z[i] = std::min(end - i, z[i - left]);
        while (i + z[i] < n && s[n-1-z[i]] == s[n-1-i-z[i]]) ++z[i];
        if (i + z[i] > end) { left = i; end = i + z[i]; }
        if (z[i] > best) { best = z[i]; p = i; }
    }
    std::printf("N=%d ones=%d best=%d p=%d onset=%d cost=%d\n",
                n, ones, best, p, n-p-best, n-best);
    std::fflush(stdout);
}

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    char* tail;
    long count = std::strtol(argv[1], &tail, 10);
    if (*tail || count < 1 || count > (1L << 29)) return 2;
    int n = static_cast<int>(count);
    std::vector<Word> a((n+63)/64+1), b(a.size());
    Word *x = a.data()+1, *y = b.data()+1; // sentinel at index -1
    x[0] = 1;
    Bytes out(n);
    for (int t = 0; t < n; ++t) {
        out[t] = (x[t/64] >> (t%64)) & 1;
        if (t+1 == n || ((t+1) & t) == 0) report(out, t+1);
        if (t+1 == n) break;
        // Intersect forward seed cone and backward final-center cone.
        int lo = std::max(0, 2*(t+1)-(n-1)), hi = std::min(2*(t+1), n-1);
        step(x, y, lo/64, hi/64);
        std::swap(x,y);
    }
    std::FILE* f = std::fopen(argv[2], "wb");
    if (!f) return 1;
    auto written = std::fwrite(out.data(), 1, n, f);
    return std::fclose(f) || written != out.size();
}

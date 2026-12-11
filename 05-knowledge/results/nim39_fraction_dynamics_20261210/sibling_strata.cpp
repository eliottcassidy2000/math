// Exact native Collatz direction strata from the two sibling derivative tables.
// c++ -O3 -std=c++17 -pthread sibling_strata.cpp -o /tmp/sibling-strata
// sibling-strata WIDTH [THREADS [PREFIX_BITS [SAMPLES_PER_PREFIX]]]
// To count Q_h(ax+b), append --affine a b to any of the forms above.
// A positive sample count is for timing only. Omit it for an exhaustive count.
// See SIBLING-ENERGY.md. With N=2^(WIDTH-1), the even parent derivatives add
// the two child histograms and the odd parent energy is their inner product.
// Each child row uses one representative of x, x xor d, and their top-bit
// translates. The companion row d xor (N/2) exchanges the two top output bins.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

using Count = std::uint64_t;
using Word = std::uint32_t;
using High = std::uint16_t;
using Clock = std::chrono::steady_clock;

struct Pair {
    const High* first;
    const High* second;
};
struct Bucket {
    std::vector<Pair> a, b;
};

struct Board {
    Word size, half, low, row;
    std::vector<High> a, b;
    std::vector<std::vector<Bucket>> groups;

    Board(int width, int prefix, Word slope, Word offset)
        : size(1u << (width - 1)), half(size / 2), low(1u << prefix),
          row(half / low), a(half), b(half), groups(low) {
        std::vector<Word> q{0};
        for (Word n = 1; n < size; n *= 2) {
            std::vector<Word> next(2 * n);
            for (Word x = 0; x < n; ++x) {
                next[2*x] = 2 * q[x];
                next[2*x+1] = 1 + 2 * q[(3*x+2) & (n-1)];
            }
            q.swap(next);
        }
        // The even preimage child has suffix Q(slope*x+even_offset).
        // The odd one has suffix Q(3*(slope*x+odd_offset)+2).
        const Word even_input = offset & 1;
        const Word even_offset = (slope * even_input + offset) / 2;
        const Word odd_offset = (slope * (1-even_input) + offset - 1) / 2;
        auto even_word = [&](Word x) { return q[(slope*x + even_offset) & (size-1)]; };
        auto odd_word = [&](Word x) { return q[(3*(slope*x + odd_offset) + 2) & (size-1)]; };
        for (Word x = 0; x < half; ++x) {
            const Word slot = (x % low) * row + x / low;
            a[slot] = static_cast<High>(even_word(x) >> prefix);
            b[slot] = static_cast<High>(odd_word(x) >> prefix);
        }
        for (Word d = 0; d < low; ++d) {
            std::vector<Bucket> bins(low);
            for (Word x = 0; x < low; ++x) {
                if (x & (d & -d)) continue;
                const Word y = x ^ d;
                auto& ga = bins[(even_word(x) ^ even_word(y)) & (low-1)].a;
                auto& gb = bins[(odd_word(x) ^ odd_word(y)) & (low-1)].b;
                ga.push_back({&a[x*row], &a[y*row]});
                gb.push_back({&b[x*row], &b[y*row]});
            }
            for (auto& bucket : bins)
                if (!bucket.a.empty() || !bucket.b.empty())
                    groups[d].push_back(std::move(bucket));
        }
    }
};

struct Worker {
    std::vector<Word> hist_a, hist_b;
    std::vector<Count> strata;
    explicit Worker(const Board& board, int width)
        : hist_a(board.row*2), hist_b(board.row*2), strata(width) {}

    // Within each contiguous chunk, the partner index toggles only upper bits.
    // The low error bits are constant on each row and already selected by bucket.
    static void fill(const std::vector<Pair>& rows, Word high_mask,
                     Word row_size, Word select, std::vector<Word>& hist) {
        std::fill(hist.begin(), hist.end(), 0);
        for (Pair p : rows) {
            if (!select) {
                for (Word i = 0; i < row_size; ++i)
                    ++hist[p.first[i] ^ p.second[i ^ high_mask]];
            } else {
                for (Word base = 0; base < row_size; base += 2*select)
                    for (Word i = base; i < base + select; ++i)
                        ++hist[p.first[i] ^ p.second[i ^ high_mask]];
            }
        }
    }

    void direction(const Board& board, Word lo, Word hi) {
        const Word d = hi * board.low + lo;
        if (!d) return;
        Count squares = 0, cross = 0;
        const Word select = lo ? 0 : (hi & -hi);
        for (const Bucket& g : board.groups[lo]) {
            if (g.a.empty() || g.b.empty()) {
                fill(g.a.empty() ? g.b : g.a, hi, board.row, select, hist_a);
                for (Word v : hist_a) squares += Count(v)*v;
            } else {
                fill(g.a, hi, board.row, select, hist_a);
                fill(g.b, hi, board.row, select, hist_b);
                for (std::size_t j = 0; j < hist_a.size(); ++j) {
                    const Word x = hist_a[j], y = hist_b[j];
                    squares += Count(x+y)*(x+y);
                    cross += Count(x)*y;
                }
            }
        }
        // Four raw corners per representative and two distinct lifted rows:
        // 2*4^2 for the even table and 4*2*4^2 for the odd inner product.
        strata[1+__builtin_ctz(d)] += 32 * squares;
        strata[0] += 128 * cross;
    }
};

int main(int argc, char** argv) {
    try {
        const bool affine = argc >= 5 && std::string(argv[argc-3]) == "--affine";
        std::int64_t supplied_slope = 1, supplied_offset = 0;
        if (affine) {
            supplied_slope = std::stoll(argv[argc-2]);
            supplied_offset = std::stoll(argv[argc-1]);
            argc -= 3;
        }
        if (argc < 2 || argc > 5)
            throw std::runtime_error("usage: sibling-strata WIDTH [THREADS [PREFIX_BITS [SAMPLES_PER_PREFIX]]] [--affine A B]");
        const int h = std::stoi(argv[1]);
        const int threads = argc > 2 ? std::stoi(argv[2]) : 1;
        const int prefix = argc > 3 ? std::stoi(argv[3]) : std::min(h-2, 8);
        const int sample = argc > 4 ? std::stoi(argv[4]) : 0;
        if (h < 2 || h > 24 || threads < 1 || threads > 32 || prefix < 0 ||
            prefix > std::min(11,h-2) || h-1-prefix > 16 || sample < 0)
            throw std::runtime_error("require width 2..24, 1..32 threads, prefix 0..min(11,width-2), suffix at most 16 bits, nonnegative sample");
        const Word mask = (Word(1) << h) - 1;
        const Word slope = Word(supplied_slope) & mask, offset = Word(supplied_offset) & mask;
        if (!(slope & 1)) throw std::runtime_error("affine slope must be odd");
        const Board board(h, prefix, slope, offset);
        const Word per_prefix = sample ? std::min<Word>(sample,board.row) : board.row;
        const bool complete = per_prefix == board.row;
        const Word jobs = board.low * per_prefix;
        // A job cycles over all low prefixes first; sampled high masks span the board.
        std::atomic<Word> next{0}, done{0};
        std::vector<Worker> workers;
        for (int t = 0; t < threads; ++t) workers.emplace_back(board,h);
        std::vector<std::thread> pool;
        std::mutex progress;
        const auto start = Clock::now();
        auto last_report = start;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&,t] {
                constexpr Word block = 16;
                while (true) {
                    const Word begin = next.fetch_add(block);
                    if (begin >= jobs) return;
                    const Word end = std::min(jobs, begin+block);
                    for (Word j = begin; j < end; ++j) {
                        const Word lo = j % board.low;
                        const Word hi = ((j / board.low)*2654435761u + lo*2246822519u) & (board.row-1);
                        workers[t].direction(board,lo,hi);
                    }
                    done.fetch_add(end-begin);
                    std::lock_guard<std::mutex> lock(progress);
                    const auto now = Clock::now();
                    if (std::chrono::duration<double>(now-last_report).count() >= 90) {
                        std::cerr << "width=" << h << " completed=" << done.load() << '/'
                                  << jobs << " seconds="
                                  << std::chrono::duration<double>(now-start).count() << std::endl;
                        last_report = now;
                    }
                }
            });
        }
        for (auto& th : pool) th.join();
        std::vector<Count> strata(h);
        for (auto& w : workers)
            for (int i = 0; i < h; ++i) strata[i] += w.strata[i];
        // Child rows zero and top bit are deterministic for both siblings.
        const Count special = Count(board.size)*board.size;
        strata[0] += 8 * special;
        strata.back() += 4 * special;
        Count raw = 4*special; // Zero direction.
        for (Count x : strata) raw += x;
        std::cout << (complete ? (affine ? "affine" : "ordinary") : "sample");
        if (affine) std::cout << " a=" << slope << " b=" << offset;
        std::cout << " h=" << h << " raw=" << raw << " strata=";
        for (Count x : strata) std::cout << ' ' << x;
        std::cout << std::endl;
        const double sec = std::chrono::duration<double>(Clock::now()-start).count();
        std::cerr << "width=" << h << " prefix=" << prefix << " threads=" << threads
                  << " jobs=" << jobs << " seconds=" << sec
                  << " projected_full_seconds=" << sec * board.half / jobs << std::endl;
    } catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        return 2;
    }
}

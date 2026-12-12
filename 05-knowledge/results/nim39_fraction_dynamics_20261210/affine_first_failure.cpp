// Partition the unrestricted energy difference by the first bit the rival fails.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <thread>
#include <stdexcept>
#include <string>
#include <vector>

using Count = std::uint64_t;
using Word = std::uint32_t;
using Entry = std::uint64_t;

std::vector<Word> parity_table(int h) {
    std::vector<Word> q{0};
    for (int bit = 0; bit < h; ++bit) {
        const Word size = q.size();
        std::vector<Word> next(2*size);
        for (Word x = 0; x < size; ++x) {
            next[2*x] = 2*q[x];
            next[2*x+1] = 2*q[(3*x+2) & (size-1)] + 1;
        }
        q.swap(next);
    }
    return q;
}

struct Census {
    std::vector<Count> misses;
    Count same = 0;
    explicit Census(int h) : misses(h) {}
};

void count_pairs(const std::vector<Entry>& sorted, size_t first, size_t last,
                 int h, Census& census) {
    const Entry difference = sorted[first] ^ sorted[last-1];
    if (difference == 0) {
        const Count size = last-first;
        census.same += size*(size-1)/2;
        return;
    }
    const int bit = 63-__builtin_clzll(difference);
    const Entry split_value = (sorted[first] >> (bit+1) << (bit+1)) + (Entry(1) << bit);
    const auto split = std::lower_bound(sorted.begin()+first, sorted.begin()+last, split_value);
    const size_t mid = split-sorted.begin();
    census.misses[h-1-bit] += Count(mid-first)*(last-mid);
    count_pairs(sorted, first, mid, h, census);
    count_pairs(sorted, mid, last, h, census);
}

void reduce(std::vector<Entry>& entries, int h, Census& census) {
    std::sort(entries.begin(), entries.end());
    for (size_t i = 0; i < entries.size();) {
        size_t end = i+1;
        while (end < entries.size() && entries[i] >> h == entries[end] >> h) ++end;
        count_pairs(entries, i, end, h, census);
        i = end;
    }
}

void run(int h, int workers) {
    const Word n = 1u << h, top = n/2;
    const auto q = parity_table(h);
    std::vector<Word> nine(n), other(n), reverse(n);
    for (Word x = 0; x < n; ++x) {
        nine[q[x]] = (9*x+2) & (n-1);
        other[q[x]] = (27*x+14) & (n-1);
        reverse[x] = (reverse[x/2] >> 1) | ((x&1) << (h-1));
    }
    std::vector<Census> wins(workers,Census(h)), losses(workers,Census(h));
    auto scan = [&](int worker) {
        std::vector<Entry> first(n/4), second(n/4);
        for (Word d = 1+worker; d < top; d += workers) {
            const Word pivot = 1u << (31-__builtin_clz(d));
            size_t idx = 0;
            for (Word base = 0; base < top; base += 2*pivot) {
                for (Word x = base; x < base+pivot; ++x) {
                    const Word u = nine[x] ^ nine[x^d], v = other[x] ^ other[x^d];
                    first[idx] = (Entry(u) << h) | reverse[v];
                    second[idx] = (Entry(v) << h) | reverse[u];
                    ++idx;
                }
            }
            reduce(first, h, wins[worker]);
            reduce(second, h, losses[worker]);
        }
    };
    std::vector<std::thread> pool;
    for (int i = 0; i < workers; ++i) pool.emplace_back(scan,i);
    for (auto& worker : pool) worker.join();
    Census positive(h), negative(h);
    for (int i = 0; i < workers; ++i) {
        positive.same += wins[i].same;
        negative.same += losses[i].same;
        for (int j = 0; j < h; ++j) {
            positive.misses[j] += wins[i].misses[j];
            negative.misses[j] += losses[i].misses[j];
        }
    }
    if (positive.same != negative.same) throw std::logic_error("joint counts disagree");
    // d=0 and top each contribute n^2; diagonal representatives contribute
    // 16 times n/4 for each of the other n-2 directions.
    const Count common = 2*Count(n)*n + Count(n-2)*4*n + 64*positive.same;
    std::cout << "h=" << h << " common=" << common << "\n";
    for (int bit = 0; bit < h; ++bit)
        std::cout << bit << ' ' << 64*positive.misses[bit] << ' '
                  << 64*negative.misses[bit] << "\n";
    std::cout << std::flush;
}

int main(int argc, char** argv) {
    if (argc != 3 && argc != 4) return 1;
    const int first = std::stoi(argv[1]), last = std::stoi(argv[2]);
    const int workers = argc == 4 ? std::stoi(argv[3]) : 1;
    if (first < 2 || first > last || last > 20 || workers < 1 || workers > 32)
        throw std::invalid_argument("expected FIRST LAST with 2 <= FIRST <= LAST <= 20 and optional 1..32 threads");
    for (int h = first; h <= last; ++h) run(h,workers);
}

// Progressive exact search for Collatz parity sections. One writer per directory.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Count = std::uint64_t;
using Clock = std::chrono::steady_clock;
namespace fs = std::filesystem;

struct Progress {
    Count next = 0;
    Count best = 0;
    Count winners = 0;
    Count classical = 0;
    int best_a = 0;
    int best_b = 0;
    double seconds = 0;
};

std::vector<int> parity_table(int depth) {
    std::vector<int> table{0};
    for (int h = 1; h <= depth; ++h) {
        const int half = 1 << (h - 1);
        std::vector<int> next(half * 2);
        for (int x = 0; x < half; ++x) {
            next[2*x] = 2 * table[x];
            next[2*x + 1] = 1 + 2 * table[(3*x + 2) & (half - 1)];
        }
        table.swap(next);
    }
    return table;
}

Count energy(const std::vector<int>& code, int a, int b, std::vector<int>& section,
             std::vector<int>& counts, std::vector<Count>* by_valuation = nullptr,
             std::vector<Count>* point_degrees = nullptr) {
    const int n = int(code.size());
    const int half = n / 2;
    // Every section commutes with top-bit toggling. Only its lower half is needed.
    int address = b;
    for (int x = 0; x < half; ++x) {
        section[x] = code[address];
        address = (address + a) & (n - 1);
    }

    Count result = 2 * Count(n) * n;  // Differences 0 and the top bit.
    if (point_degrees) std::fill(point_degrees->begin(), point_degrees->end(), 2 * Count(n));
    if (by_valuation) by_valuation->back() = Count(n) * n;
    for (int d = 1; d < half; ++d) {
        const int bit = d & -d;
        const int shift = __builtin_ctz(static_cast<unsigned>(d)) + 1;
        std::fill_n(counts.begin(), n >> shift, 0);
        Count sum_squares = 0;
        // Each Klein-four orbit of x has one member in the low half with bit clear.
        for (int base = 0; base < half; base += 2*bit) {
            for (int x = base; x < base + bit; ++x) {
                const int y = section[x] ^ section[x ^ d];
                // v2(y)=v2(d), so these high bits index all possible y bijectively.
                int& count = counts[y >> shift];
                sum_squares += 2*count + 1;
                ++count;
            }
        }
        if (point_degrees) {
            for (int x = 0; x < half; ++x) {
                const int y = section[x] ^ section[x ^ d];
                (*point_degrees)[x] += 8 * counts[y >> shift];
            }
        }
        result += 32 * sum_squares;
        if (by_valuation) (*by_valuation)[shift-1] += 32 * sum_squares;
    }
    return result;
}

Progress read_progress(const fs::path& file, int depth, Count total) {
    Progress p;
    if (!fs::exists(file)) return p;
    std::ifstream input(file);
    std::string format;
    int stored_depth = 0;
    if (!(input >> format >> stored_depth >> p.next >> p.best >> p.winners >>
          p.classical >> p.best_a >> p.best_b >> p.seconds) ||
        format != "nim39-section-v1" || stored_depth != depth || p.next > total ||
        p.winners > p.next || (p.next && (!p.winners || !p.classical)) ||
        p.seconds < 0)
        throw std::runtime_error("invalid checkpoint " + file.string());
    return p;
}

void save(const fs::path& file, int depth, const Progress& p) {
    fs::path temp = file;
    temp += ".tmp";
    std::ofstream out(temp);
    out << "nim39-section-v1 " << depth << ' ' << p.next << ' ' << p.best << ' '
        << p.winners << ' ' << p.classical << ' ' << p.best_a << ' '
        << p.best_b << ' ' << std::setprecision(12) << p.seconds << '\n';
    out.close();
    if (!out) throw std::runtime_error("cannot write " + temp.string());
    fs::rename(temp, file);
}

void report(int h, Count total, const Progress& p) {
    std::cout << (p.next == total ? "complete" : "partial") << " h=" << h
              << " representatives=" << p.next << '/' << total
              << " best=" << p.best << " witness=(" << p.best_a << ',' << p.best_b
              << ") winning_representatives_so_far=" << p.winners
              << " raw=" << p.classical << " seconds=" << std::fixed
              << std::setprecision(3) << p.seconds << std::endl;
}

void check_receipt(int h, const Progress& p) {
    constexpr std::array<Count, 9> maxima{0, 0, 0, 512, 2560, 12800, 64000, 326144, 1573888};
    constexpr std::array<Count, 9> counts{0, 0, 0, 16, 64, 256, 528, 16, 16};
    if (h <= 8 && (p.best != maxima[h] || p.winners*16 != counts[h]))
        throw std::runtime_error("disagrees with unreduced exhaustive receipt");
}

int run(int first, int last, const fs::path& directory, double allowed_seconds) {
    if (first < 3 || first > last || last > 19 || allowed_seconds < 0)
        throw std::runtime_error("require 3 <= first <= last <= 19, and nonnegative seconds");
    fs::create_directories(directory);
    const auto launch = Clock::now();
    for (int h = first; h <= last; ++h) {
        const int quarter = 1 << (h-2);
        const Count total = Count(quarter) * (quarter/2);
        const auto file = directory / ("depth-" + std::to_string(h) + ".txt");
        Progress p = read_progress(file, h, total);
        if (p.next == total) {
            check_receipt(h, p);
            report(h, total, p);
            continue;
        }
        const auto code = parity_table(h);
        std::vector<int> section(code.size()/2), counts(code.size()/2);
        auto since_save = Clock::now();
        while (p.next < total) {
            const int a = 2 * int(p.next / quarter) + 1;
            const int b = int(p.next % quarter);
            const Count value = energy(code, a, b, section, counts);
            if (!p.next) p.classical = value;
            if (value > p.best) {
                p.best = value;
                p.best_a = a;
                p.best_b = b;
                p.winners = 0;
            }
            if (value == p.best) ++p.winners;
            ++p.next;
            const auto now = Clock::now();
            const double elapsed = std::chrono::duration<double>(now-since_save).count();
            const bool expired = allowed_seconds > 0 &&
                std::chrono::duration<double>(now-launch).count() >= allowed_seconds;
            if (p.next == total || expired || elapsed >= 30) {
                p.seconds += elapsed;
                if (p.next == total) check_receipt(h, p);
                save(file, h, p);
                report(h, total, p);
                since_save = now;
            }
            if (expired) return 0;
        }
    }
    return 0;
}

// Evaluate selected affine sections directly; completeness depends on the supplied list.
int selected_rows(int h, const fs::path& source) {
    // At width 21 the unrestricted upper bound on the count is still 2^63.
    if (h < 3 || h > 21) throw std::runtime_error("selected sections require depth 3 through 21");
    std::ifstream file(source);
    if (!file) throw std::runtime_error("cannot read section list");
    const int n = 1 << h;
    const auto code = parity_table(h);
    std::vector<int> section(n/2), counts(n/2);
    int a, b;
    while (file >> a) {
        if (!(file >> b) || a < 1 || a >= n/4 || !(a&1) || b < 0 || b >= n/4)
            throw std::runtime_error("invalid selected section");
        std::cout << a << ' ' << b << ' ' << energy(code,a,b,section,counts) << std::endl;
    }
    if (!file.eof()) throw std::runtime_error("invalid selected section list");
    return 0;
}

// Counts successful triples by the odd-step count at a distinguished corner.
int slope_rows(int h, const fs::path& output) {
    if (h < 3 || h > 15) throw std::runtime_error("slope rows require depth 3 through 15");
    std::ofstream file(output);
    if (!file) throw std::runtime_error("cannot write slope rows");
    const int n = 1 << h;
    const auto code = parity_table(h);
    std::vector<int> section(n/2), counts(n/2);
    std::vector<Count> degrees(n/2), row(h+1);
    for (int a = 1; a < n/4; a += 2) {
        for (int b = 0; b < n/4; ++b) {
            const Count total = energy(code, a, b, section, counts, nullptr, &degrees);
            std::fill(row.begin(), row.end(), 0);
            for (int x = 0; x < n/2; ++x) {
                const int weight = __builtin_popcount(static_cast<unsigned>(section[x] & (n/2-1)));
                row[weight] += degrees[x];
                row[weight+1] += degrees[x];
            }
            Count check = 0;
            file << a << ' ' << b;
            for (Count v : row) {
                check += v;
                file << ' ' << v;
            }
            file << '\n';
            if (check != total) throw std::runtime_error("point degrees do not sum to energy");
        }
    }
    file.close();
    if (!file) throw std::runtime_error("failed writing slope rows");
    return 0;
}

// Weighted four-corner energy for selected sections. Integer weights are fourth roots.
int weighted_rows(int h, const fs::path& requests) {
    if (h < 3 || h > 13) throw std::runtime_error("weighted rows require depth 3 through 13");
    const int n = 1 << h;
    const auto code = parity_table(h);
    std::ifstream input(requests);
    if (!input) throw std::runtime_error("cannot open weighted rows");
    std::vector<int> section(n);
    std::vector<Count> bucket(n), weight(n), by_popcount(h+1);
    int a, b;
    while (input >> a) {
        if (!(input >> b) || a < 1 || a >= n/4 || !(a&1) || b < 0 || b >= n/4)
            throw std::runtime_error("invalid weighted section");
        for (auto& w : by_popcount)
            if (!(input >> w) || w == 0 || w > 100000)
                throw std::runtime_error("invalid fourth-root weight");
        for (int x = 0; x < n; ++x) {
            section[x] = code[(a*x+b) & (n-1)];
            weight[x] = by_popcount[__builtin_popcount(static_cast<unsigned>(section[x]))];
        }
        unsigned __int128 total = 0;
        for (int d = 0; d < n; ++d) {
            // The difference has the same valuation as d. Compact the output buckets.
            const int shift = d ? __builtin_ctz(static_cast<unsigned>(d))+1 : h;
            std::fill_n(bucket.begin(), n >> shift, 0);
            if (!d) {
                for (Count w : weight) bucket[0] += w*w;
            } else {
                const int bit = d & -d;
                for (int base = 0; base < n; base += 2*bit) {
                    for (int x = base; x < base+bit; ++x) {
                        const int y = x ^ d;
                        bucket[(section[x]^section[y]) >> shift] += 2*weight[x]*weight[y];
                    }
                }
            }
            for (int j = 0; j < (n >> shift); ++j)
                total += static_cast<unsigned __int128>(bucket[j])*bucket[j];
        }
        // At the accepted precisions, total <= n^3 * 100000^4 fits in 128 bits.
        std::string decimal;
        do {
            decimal.push_back(static_cast<char>('0' + total%10));
            total /= 10;
        } while (total);
        std::reverse(decimal.begin(), decimal.end());
        std::cout << a << ' ' << b << ' ' << decimal << '\n';
    }
    if (!input.eof()) throw std::runtime_error("invalid weighted request file");
    return 0;
}

// Largest normalized gain E_h(F)-E_{h-1}(F) over every affine symmetry class.
int rise_rows(int first, int last) {
    if (first < 4 || last < first || last > 13)
        throw std::runtime_error("rise rows require an interval in depths 4..13");
    std::vector<Count> parent;
    for (int h = first-1; h <= last; ++h) {
        const int n = 1 << h, quarter = n/4;
        auto q = parity_table(h);
        std::vector<int> section(n/2), counts(n/2);
        auto index = [](int a, int b, int width) {
            return (a/2)*width + b;
        };
        std::vector<Count> current((quarter/2)*quarter);
        Count best = 0, multiplicity = 0;
        int best_a = 0, best_b = 0;
        for (int a = 1; a < quarter; a += 2) {
            for (int b = 0; b < quarter; ++b) {
                Count raw = energy(q,a,b,section,counts);
                current[index(a,b,quarter)] = raw;
                if (parent.empty()) continue;
                int ap = a, bp = b;
                if (ap >= quarter/2) {
                    bp -= ap;
                    ap = quarter-ap;
                }
                bp &= quarter/2-1;
                Count rise = raw - 4 * parent[index(ap,bp,quarter/2)];
                if (rise > best) {
                    best = rise;
                    best_a = a;
                    best_b = b;
                    multiplicity = 0;
                }
                if (rise == best) ++multiplicity;
            }
        }
        if (!parent.empty()) {
            std::cout << "h=" << h << " delta_numerator=" << best
                      << " a=" << best_a << " b=" << best_b
                      << " maximizers=" << multiplicity << " tested=" << current.size()
                      << std::endl;
        }
        parent.swap(current);
    }
    return 0;
}

int main(int argc, char** argv) {
    if (argc != 4 && argc != 5) {
        std::cerr << "usage: section_search FIRST_DEPTH LAST_DEPTH CHECKPOINT_DIRECTORY [WALL_SECONDS]\n"
                     "       section_search --ordinary|--strata|--rise FIRST_DEPTH LAST_DEPTH\n"
                     "       section_search --selected DEPTH REQUESTS\n"
                     "       section_search --slope-rows DEPTH OUTPUT\n"
                     "       section_search --weighted DEPTH REQUESTS\n";
        return 2;
    }
    try {
        const std::string mode = argv[1];
        if (argc == 4 && mode == "--rise") return rise_rows(std::stoi(argv[2]),std::stoi(argv[3]));
        if (argc == 4 && mode == "--selected") return selected_rows(std::stoi(argv[2]), argv[3]);
        if (argc == 4 && mode == "--weighted") return weighted_rows(std::stoi(argv[2]), argv[3]);
        if (argc == 4 && mode == "--slope-rows") return slope_rows(std::stoi(argv[2]), argv[3]);
        if (argc == 4 && (mode == "--ordinary" || mode == "--strata")) {
            const int first = std::stoi(argv[2]);
            const int last = std::stoi(argv[3]);
            // Each surviving triple has at most eight lifts. The native 21-bit
            // count 291563760471488 times 8^5 still fits in uint64_t.
            if (first < 1 || first > last || last > 26)
                throw std::runtime_error("ordinary mode requires 1 <= first <= last <= 26");
            for (int h = first; h <= last; ++h) {
                const auto code = parity_table(h);
                std::vector<int> section(code.size()/2), counts(code.size()/2);
                std::vector<Count> parts(h, 0);
                const bool strata = mode == "--strata";
                const Count raw = energy(code, 1, 0, section, counts, strata ? &parts : nullptr);
                std::cout << "ordinary h=" << h << " raw=" << raw;
                if (strata) {
                    Count check = Count(code.size())*code.size();
                    std::cout << " strata=";
                    for (Count part : parts) {
                        check += part;
                        std::cout << ' ' << part;
                    }
                    if (check != raw) throw std::runtime_error("stratum sum");
                }
                std::cout << std::endl;
            }
            return 0;
        }
        return run(std::stoi(argv[1]), std::stoi(argv[2]), argv[3], argc == 5 ? std::stod(argv[4]) : 0);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

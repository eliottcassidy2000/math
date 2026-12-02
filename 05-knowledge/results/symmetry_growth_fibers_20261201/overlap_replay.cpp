// Exact prime-power bad-mask intersections, using positive signed representatives.
// Compile with c++ -std=c++17 -O3 overlap_replay.cpp -o /tmp/overlap_replay
// Run /tmp/overlap_replay for p=7, k=3..8 (default). Pass 3 or 5 for the
// corresponding finite prime cases preceding the uniform large-depth bound.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

using Integer = std::int64_t;

// Sum floor((a*i+b)/m) for 0 <= i < n. Euclidean reciprocity interchanges
// the lattice-point rows and columns after removing the integral quotients.
Integer floor_sum(Integer n, Integer m, Integer a, Integer b) {
    Integer total = 0;
    while (true) {
        if (a >= m) {
            total += (n * (n - 1) / 2) * (a / m);
            a %= m;
        }
        if (b >= m) {
            total += n * (b / m);
            b %= m;
        }
        const Integer height = a * n + b;
        if (height < m) {
            return total;
        }
        n = height / m;
        b = height % m;
        std::swap(a, m);
    }
}

Integer intersection_including_nonunits(Integer modulus, Integer ratio, Integer prime) {
    const Integer bound = (modulus / prime - 1) / 2;
    ratio %= modulus;
    // The difference of floors removes precisely the residues in
    // [bound+1, modulus-bound-1]. Shifting i to t=i+1 accounts for both offsets.
    return bound + floor_sum(bound, modulus, ratio, ratio + bound)
                 - floor_sum(bound, modulus, ratio, ratio + modulus - bound - 1);
}

Integer direct_intersection(Integer modulus, Integer ratio, Integer prime) {
    const Integer bound = (modulus / prime - 1) / 2;
    Integer count = 0;
    for (Integer t = 1; t <= bound; ++t) {
        const Integer residue = (t * ratio) % modulus;
        if (t % prime != 0 && std::min(residue, modulus - residue) <= bound) {
            ++count;
        }
    }
    return count;
}

void print_ratios(const std::vector<Integer>& ratios) {
    for (std::size_t j = 0; j < ratios.size(); ++j) {
        if (j) {
            std::cout << ',';
        }
        std::cout << ratios[j];
    }
}

void census(int depth, Integer modulus, Integer prime) {
    const Integer parent = modulus / prime;
    const Integer bound = (parent - 1) / 2;
    const Integer mask_size = bound - bound / prime;
    const Integer cross_pairs = prime == 3 ? 6 : 3 * prime - 4;
    Integer minimum = mask_size + 1;
    Integer maximum = -1;
    Integer examined = 0;
    std::vector<Integer> minimizers, maximizers;
    for (Integer ratio = 1; ratio <= modulus / 2; ++ratio) {
        if (ratio % prime == 0 || ratio % parent == 1 || ratio % parent == parent - 1) {
            continue;
        }
        const Integer count = intersection_including_nonunits(modulus, ratio, prime)
                            - intersection_including_nonunits(parent, ratio, prime);
        if (depth <= 5 && count != direct_intersection(modulus, ratio, prime)) {
            std::cerr << "Direct check disagrees at " << modulus << ' ' << ratio << '\n';
            std::exit(1);
        }
        if (count < minimum) {
            minimum = count;
            minimizers.clear();
        }
        if (count == minimum) {
            minimizers.push_back(ratio);
        }
        if (count > maximum) {
            maximum = count;
            maximizers.clear();
        }
        if (count == maximum) {
            maximizers.push_back(ratio);
        }
        ++examined;
    }
    if (examined != (modulus - parent) / 2 - prime) {
        std::cerr << "Incorrect ratio universe at " << modulus << '\n';
        std::exit(1);
    }
    std::cout << "p=" << prime << " k=" << depth << " N=" << modulus << " ratios=" << examined
              << " mask=" << mask_size << " min=" << minimum << " [";
    print_ratios(minimizers);
    std::cout << "] max=" << maximum << " [";
    print_ratios(maximizers);
    std::cout << "] " << cross_pairs << "min-mask=" << cross_pairs * minimum - mask_size
              << " mask-(2max-min)=" << mask_size - 2 * maximum + minimum << std::endl;
}

int main(int argc, char** argv) {
    const std::string requested = argc == 1 ? "7" : argv[1];
    if (argc > 2 || (requested != "7" && requested != "5" && requested != "3")) {
        std::cerr << "Usage: overlap_replay [3|5|7]\n";
        return 2;
    }
    const Integer prime = std::stoi(requested);
    const int max_depth = prime == 7 ? 8 : (prime == 5 ? 10 : 12);
    Integer modulus = prime * prime;
    for (int depth = 3; depth <= max_depth; ++depth) {
        modulus *= prime;
        census(depth, modulus, prime);
    }
}

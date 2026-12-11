// Physical single-bit questions on the first composite Fermat norm circle.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using Word = std::uint64_t;
using Question = std::uint32_t;
constexpr Word polynomial = UINT64_C(0xb6db6ddbb76db6db); // lower terms of degree 64
constexpr Word period = (Word(1) << 32)+1;
constexpr Question questions = Question(1) << 25;

// Coordinate coefficients of later recurrence symbols in terms of the first 64 bits.
Word step(Word x) {
    return (x << 1) ^ (polynomial & (Word(0)-(x >> 63)));
}

Word product(Word x, Word y) {
    Word result = 0;
    while (y) {
        if (y & 1) result ^= x;
        x = step(x);
        y >>= 1;
    }
    return result;
}

Word coefficient(Word j) {
    Word result = 1, x = 2;
    while (j) {
        if (j & 1) result = product(result, x);
        x = product(x, x);
        j >>= 1;
    }
    return result;
}

Question question(Word x) {
    const Word v = (x>>1) ^ (x>>2) ^ (x>>8) ^ (x>>11)
                 ^ (x>>16) ^ (x>>19) ^ (x>>25) ^ (x>>26);
    Question result = 0;
    for (int r = 0; r < 5; ++r)
        result |= Question((v >> (8*r)) & 31) << (5*r);
    return result;
}

Word norm(Word x) {
    Word y = x;
    for (int j = 0; j < 32; ++j) y = product(y,y);
    return product(x,y);
}

bool board_symmetries() {
    const Word a = coefficient(64);
    const std::array<Word,8> expected = {
        1,UINT64_C(0x1a586e00928058),UINT64_C(0x1a586e00928058),1,
        UINT64_C(0x23e8803b3d2477fb),UINT64_C(0xfbe8695633a53808),
        UINT64_C(0xfbe8695633a53808),UINT64_C(0x23e8803b3d2477fb)
    };
    for (int s = 0; s < 8; ++s) {
        Word moved = 0;
        for (int j = 0; j < 64; ++j) {
            int r = j/8, c = j%8;
            if (s & 4) std::swap(r,c);
            if (s & 1) r = 7-r;
            if (s & 2) c = 7-c;
            moved |= ((a>>j)&1) << (8*r+c);
        }
        if (norm(moved) != expected[s]) return false;
    }
    return true;
}

bool witnesses() {
    constexpr std::array<Word,30> site = {
        36782175,77609986,1,17472668,40776223,2592727,
        12991028,62873553,6,14736630,739432,29712779,
        36282933,33820113,53228715,5917125,21058473,24288424,
        5884681,18546844,41845385,13231682,2514700,71444796,
        15887291,48,57477401,7495584,30713424,55
    };
    std::array<Question,30> wanted{};
    int data = 0;
    for (unsigned index = 1; index <= 30; ++index) {
        if ((index & (index-1)) == 0) continue;
        const Question unit = Question(1) << data++;
        wanted[index-1] = unit;
        for (unsigned check = 1; check <= 16; check *= 2)
            if (index & check) wanted[check-1] |= unit;
    }
    for (int j = 0; j < 30; ++j)
        if (question(coefficient(site[j])) != wanted[j]) return false;
    return coefficient(period) == 1 && coefficient(period/641) != 1
         && coefficient(period/6700417) != 1;
}

int census() {
    std::vector<Question> count(questions, 0);
    Word x = 1, first_full = 0;
    Question seen = 0, last = 0;
    for (Word j = 0; j < period; ++j) {
        const Question value = question(x);
        if (count[value]++ == 0 && ++seen == questions) {
            first_full = j+1;
            last = value;
            std::cout << "first full prefix " << first_full << ", last question " << last << std::endl;
        }
        x = step(x);
    }
    if (x != 1) return 1;
    auto low = std::min_element(count.begin(), count.end());
    auto high = std::max_element(count.begin(), count.end());
    Word total = 0, squares = 0;
    for (Question frequency : count) {
        total += frequency;
        squares += Word(frequency)*frequency;
    }
    std::cout << "seen " << seen << "; min " << *low << " at " << (low-count.begin())
              << "; max " << *high << " at " << (high-count.begin()) << "; zero " << count[0]
              << "; sum " << total << "; squares " << squares << std::endl;
    return total != period;
}

int corners() {
    // Each of the 25-bit questions keeps a 16-bit word of realized corner patterns.
    std::vector<std::uint16_t> observed(questions, 0);
    Word x = 1;
    for (Word j = 0; j < period; ++j) {
        const unsigned boundary = unsigned((x & 1) | (((x>>7)&1)<<1)
                                  | (((x>>56)&1)<<2) | ((x>>63)<<3));
        observed[question(x)] |= std::uint16_t(1U << boundary);
        x = step(x);
    }
    if (x != 1) return 1;
    std::array<Question,65536> hist{}, example{};
    for (Question v = 0; v < questions; ++v) {
        ++hist[observed[v]];
        example[observed[v]] = v;
    }
    for (unsigned mask = 0; mask < 16; ++mask) {
        Word misses = 0;
        Question absent_base = 0;
        unsigned absent_pattern = 0;
        for (unsigned signature = 0; signature < hist.size(); ++signature) {
            if (!hist[signature]) continue;
            unsigned fields = 0;
            for (unsigned c = 0; c < 16; ++c)
                if ((signature>>c)&1) fields |= 1U << (c & mask);
            for (unsigned c = 0; c < 16; ++c) {
                if ((c & mask) != c || ((fields>>c)&1)) continue;
                misses += hist[signature];
                absent_base = example[signature];
                absent_pattern = c;
            }
        }
        std::cout << "corners " << mask << " missing " << misses;
        if (misses) std::cout << " witness " << absent_base << " " << absent_pattern;
        std::cout << std::endl;
    }
    return 0;
}

int main(int argc, char** argv) {
    if (!witnesses() || !board_symmetries()) return 1;
    std::cout << "30 physical Hamming questions and exact period verified" << std::endl;
    if (argc == 1) return 0;
    if (argc == 2 && std::string(argv[1]) == "--census") return census();
    if (argc == 2 && std::string(argv[1]) == "--corners") return corners();
    return 2;
}

// Read default gentourng upper-triangle bit strings on standard input.
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <tuple>
#include <vector>

using Row = unsigned;
using Count = std::uint64_t;

Count paths(const std::vector<Row>& incoming) {
    const int n = incoming.size(), size = 1 << n;
    static Count dp[1 << 12][12];
    for (int mask = 1; mask < size; ++mask) {
        for (int ends = mask; ends; ends &= ends - 1) {
            const int last = __builtin_ctz(ends);
            const int other = mask ^ (1 << last);
            Count total = (other == 0);
            for (int pred = other & incoming[last]; pred; pred &= pred - 1)
                total += dp[other][__builtin_ctz(pred)];
            dp[mask][last] = total;
        }
    }
    Count total = 0;
    for (int last = 0; last < n; ++last)
        total += dp[size - 1][last];
    return total;
}

std::vector<Row> duplicate(const std::vector<Row>& incoming, int mark) {
    std::vector<Row> copy(incoming);
    const int next = incoming.size();
    for (int j = 0; j < next; ++j)
        if (incoming[j] & (1u << mark))
            copy[j] |= 1u << next;
    copy.push_back(incoming[mark] | (1u << mark));
    return copy;
}

Count candidate(Count scale, int width, int sign) {
    const Count x = scale << width;
    return 2*x*x - x + sign;
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    const int n = std::atoi(argv[1]);
    if (n != 9 && n != 10) return 2;
    std::map<Count, std::pair<Count, Count>> predictions;
    // A wider dyadic-scale list than required keeps the two census rows comparable.
    for (Count s = 1; s <= (1u << 14); s *= 2)
        for (int sign : {-1, 1})
            predictions[candidate(s,1,sign)] = {candidate(s,2,sign),candidate(s,3,sign)};

    Count seen = 0, width1 = 0, width2 = 0, width3 = 0;
    std::map<std::tuple<Count, Count, Count>, Count> surviving_triples;
    std::string bits;
    while (std::cin >> bits) {
        if (int(bits.size()) != n*(n-1)/2) return 2;
        std::vector<Row> incoming(n);
        int position = 0;
        for (int i = 0; i < n; ++i)
            for (int j = i+1; j < n; ++j) {
                const char bit = bits[position++];
                if (bit == '1') incoming[j] |= 1u << i;
                else if (bit == '0') incoming[i] |= 1u << j;
                else return 2;
            }
        ++seen;
        const Count first = paths(incoming);
        const auto it = predictions.find(first);
        if (it == predictions.end()) continue;
        ++width1;
        for (int mark = 0; mark < n; ++mark) {
            const auto twice = duplicate(incoming, mark);
            const Count second = paths(twice);
            if (second != it->second.first) continue;
            ++width2;
            const Count third = paths(duplicate(twice, mark));
            ++surviving_triples[{first, second, third}];
            width3 += (third == it->second.second);
        }
    }
    std::cout << "order, classes, H1 classes, H2 marks, H3 marks: "
              << n << " " << seen << " " << width1 << " " << width2 << " " << width3 << "\n";
    for (const auto& [key, frequency] : surviving_triples) {
        auto [a,b,c] = key;
        std::cout << a << " " << b << " " << c << " : " << frequency << "\n";
    }
    return width3 != 0;
}

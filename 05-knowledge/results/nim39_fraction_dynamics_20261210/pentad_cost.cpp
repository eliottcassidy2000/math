// Count coefficients in W^(2^k-1) by solving W x = W^(2^k) over the binary field.
#include <array>
#include <cstdint>
#include <iostream>
using Word = std::uint64_t;
using History = unsigned __int128;

Word weight(int k) {
    const Word s = Word(1) << k;
    const Word degree = 66*(s-1);
    History previous = 0;
    Word count = 0;
    for (Word i = 0; i <= degree+96; i += 16) {
        // Every nonzero target coefficient here is at the first position of its block.
        const unsigned input = i==0 || i==26*s || i==33*s || i==40*s || i==66*s;
        const unsigned block = (input ^ (previous>>(128-26)) ^ (previous>>(128-33))
                                ^ (previous>>(128-40)) ^ (previous>>(128-66))) & 65535;
        if (i > degree && block) return 0;
        if (i <= degree && degree < i+16 && (block >> (degree-i)) != 1) return 0;
        count += __builtin_popcount(block);
        previous = (previous>>16) | (static_cast<History>(block)<<112);
    }
    return count;
}

int main() {
    const std::array<Word,3> expected{276827681,553673141,1107351429};
    for (int k = 23; k <= 25; ++k) {
        const Word result = weight(k);
        if (result != expected[k-23]) return 1;
        std::cout << "scale 2^" << k << ", local moves " << result << '\n';
    }
}

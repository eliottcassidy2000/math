// Exact attainable displacements of the signed height recurrence.
#include <bitset>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

template<int M> void count_plane() {
    int inv = 1;
    while (inv<M && 20*inv%M!=1) ++inv;
    if (inv==M) throw std::logic_error("denominator");
    auto reduce = [](std::int64_t a) {return int((a%M+M)%M);};
    std::vector<std::bitset<M>> cur(M), nxt(M);
    cur[0][0] = true;
    int a=M-2, b=0;
    std::int64_t last=1;
    for (int k=1; k<=100; ++k) {
        std::int64_t total=0;
        for (int i=0; i<M; ++i) {
            auto const &s = cur[(i+M-b)%M];
            nxt[i] = cur[i] | (s<<a) | (s>>(M-a));
            total += nxt[i].count();
        }
        if (total<last || total>2*last) throw std::logic_error("subset counts");
        // Both scalar readings factor through b modulo M/gcd(M,30).
        constexpr int r = (M%3 == 0 ? 3 : 1);
        std::int64_t projected = 0;
        for (int j=0; j<M/r; ++j) {
            auto row = nxt[j];
            for (int u=1; u<r; ++u) row |= nxt[j+u*(M/r)];
            projected += row.count();
        }
        std::cout << M << ' ' << k << ' ' << total << ' ' << projected << '\n';
        if (M==4473 && k==29) {
            for (int j=0; j<M; ++j) if (!nxt[j].all()) {
                for (int i=0; i<M; ++i) if (!nxt[j][i])
                    std::cout << "missing " << i << ' ' << j << '\n';
            }
        }
        if (total==std::int64_t(M)*M) return;
        cur.swap(nxt);
        last = total;
        int x = reduce(std::int64_t(inv)*(25*a-225*b));
        b = reduce(std::int64_t(inv)*(-a+25*b));
        a = x;
    }
    throw std::logic_error("not saturated");
}
int main() {
    count_plane<63>();
    count_plane<71>();
    count_plane<63*71>();
}

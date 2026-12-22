# Closed pointwise section count at every prime-power depth

Combine [Euler's exact prime-power degree shift](https://github.com/eliottcassidy2000/math/commit/e9ac9e4a90a72c80505fe57fd8ffc364a9b66390) with [the all-period prime-square section theorem](https://github.com/eliottcassidy2000/math/commit/a58759b5ca17cf779c5bf48d211fdf985507f7a4). For any a>=1 choose one representative of each residue of F_p in Z/p^a, sending zero to zero. Count all anchored f(0)=0 in this section with Newton degree at most d.

Let T be the largest p-power >=p satisfying
    T/p * [1+(a-1)(p-1)] <= d.
If no such T exists, count=1. Otherwise the exact count is
    p^[min(T,d-(a-1)(T-T/p)+1)-1].
Independence of section is exact. First full pointwise primitive-T entry is T/p+(a-1)phi(T); binary entry a*phi(T) differs for odd p.

Proof: binomial translation supplies a p-power period; unique section lifts imply that f and its reduction have the same minimal period. Euler's theorem says the lifted degree is delta+(a-1)phi(T), where delta is the reduced degree. Primitive period T has minimum delta=T/p, since Delta^(T/p)=U^(T/p)-1 mod p; the nonconstant top digit binom(j,T/p) mod p attains it. Thus all greater periods are ruled out. On the T-cycle the allowed reduced words are the kernel of Delta^e for e=min(T,d-(a-1)phi(T)+1), dimension e in the cyclic Jordan module. The smaller periods are all included: their maximal lifted degree <=T/p-1+(a-1)phi(T/p) is strictly below the first T entry. Imposing f(0)=0 removes one independent dimension. Every reduced word lifts uniquely, so the formula follows.

Mod 27 pointwise periods 3,9,27 enter at 5,15,45, saturate at 6,20,62. Binary first entry is 6,18,54. Mod 16 periods 2,4,8,16 enter at 4,8,16,32, saturate at 4,9,19,39. Neither is automatically a decimal common-lift classification.

Independent cyclic scans: 32,768 period-16 words each mod8 and mod16, 6,561 period-nine words mod27, 625 period-five words mod125 using the noncanonical representatives (p+1)i mod p^a. Every least-degree stratum agrees.

Archive bridges: [Pisano ramified attachment](https://github.com/eliottcassidy2000/math/commit/94f5716c76a1056590bd70acd8cefc15f41654f2), [second fresh ternary digit in the 997 ledger](https://github.com/eliottcassidy2000/math/commit/0b533933b35e4c00b87fdfa3bfcad12170294271), [Lucas/Catalan local residues](https://github.com/eliottcassidy2000/math/commit/a67038bf27d23f2c65f3e8ef87e4ec8084c3d5e8). No pi approximation follows.

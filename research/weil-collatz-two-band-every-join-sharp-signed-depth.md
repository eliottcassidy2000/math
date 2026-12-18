# Two-band Collatz predecessors: no fresh plus join, and a sharp minus depth of three

Let M≥2 be an integer and consider positive odd labels in the actual half-open two-band window [M,4M). On rail s=±1 an odd edge is u→v=(3u+s)/2^a, with a≥1 maximal. Two paths join freshly when their last predecessors of the shared terminal are distinct. The following holds without restrictions on the starting gap, the word length or the total halving budget.

* On the plus rail there is no fresh join entirely in the window.
* On the minus rail a fresh join exists exactly when M≡1 mod 4, and is unique. Its parents are M and 4M−1, with terminal (3M−1)/2. Both backward arms can be continued to depth 2 exactly when M≡5 mod 12, and to depth 3 exactly when M≡5 mod 36. **They cannot both reach depth 4.** The two reverse-ordered exponent words of depth 3 are (3,2,3) and (1,1,1); at every possible depth the two total halving counts differ.

Consequently distinct same-length, same-halving-budget histories cannot have a shared terminal in two bands on **either** rail, for the 144 or 1440 gap or any other. Longer histories that leave the window, unequal-length joins, and synchronized unequal-budget comparisons outside the three-step description are not excluded. This does not prove descent or rule out a Collatz cycle.

## Proof

In the window each a belongs to {1,2,3}, because 2^a=(3u+s)/v < 12+1/M. Also u=(2^a v−s)/3 is integral only in one parity of a (or neither if 3 divides v). Two possible incoming arcs must therefore have exponents 1 and 3. Their parents satisfy u_large=4u_small+s. For s=+1 this exceeds the entire window. For s=−1 it forces u_small=M, u_large=4M−1. Oddness of v is exactly M≡1 mod 4; then all three labels are in the window. This pins the physical join, not merely its exponent difference.

For both arms to go back one more step, neither parent can be 0 mod 3, forcing M≡2 mod 3. Since M≥5 whenever the join exists, the only geometric option at 4M−1 is exponent 1, and the only option at M with the required parity is 2. The two new parents are

    L=(4M+1)/3,  R=(8M−1)/3.

These give depth two exactly for M≡5 mod 12. Substituting M=2,5,8 mod 9, one of L,R vanishes modulo 3 except when M≡5 mod 9; then both are 1 mod 3. Their inverse exponents must be odd. At L an exponent of 1 would leave below M; at R an exponent of 3 would leave above 4M. Thus the only continuations have exponents 3 and 1, and are

    L'=(32M+11)/9,  R'=(16M+1)/9.

Both are in the window under M≡5 mod 36, including M=5. There, L' exceeds 3M, so an inverse can use only exponent 1; that forces L'≡1 mod 3. But L'+R'=(16M+4)/3≡1 mod 3, so R' would be 0 mod 3. Depth four is therefore impossible. In the exceptional family, depth 3 itself has witness M=5: 19→7→5→7 and 9→13→19→7. The repeated labels are legal and cannot be discarded in the full graph. The exponent totals at the first three depths are (3,1), (5,2), and (8,3), respectively. A shared suffix beyond a first join adds the same depth and budget to both arms, so cannot erase any of these gaps.

## Sources and next test

- [The 144/1440 quickest-budget joins](https://github.com/eliottcassidy2000/math/blob/dc5ab814bcb551dc97cb149405137e1eec873163/research/collatz-144-1440-equal-budget-join-depth-seam-tradeoff.md#next-test-neither-shortest-budget-join-fits-a-narrow-band) measured the height cost for particular optimal budgets. The width obstruction here is independent of the budgets; it does not extend those optimal height ratios to every possible join.
- [Ordered synchronization and cooling](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/collatz-ambient-topology-and-synchronized-cooling.md) requires actual common arrival, not agreement of a finite residue clock. [Fixed-itinerary band minima](https://github.com/eliottcassidy2000/abstract-structures/blob/e28ec8f959cba671bc3063e8cf57b7cc76165c75/abstract-concepts/collatz-marked-band-minima-and-seam-compatibility.md) warns against gluing independently feasible halves. [Physical mask gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md) suggests combining the missing-arm residue with the geometric predecessor bound before any enumeration. Here the shared mark is literally L'+R' modulo three.
- The [144/1440 signed Pell phases](https://github.com/eliottcassidy2000/math/blob/ba704865b1e0159222271b20217cf41f37a89e61/research/collatz-1440-twisted-pell-signed-exponents-mod12.md) and [signed reverse forbidden-gap horizons](https://github.com/eliottcassidy2000/abstract-structures/blob/597ec8ef6796ad929ddcd456ab2a21e596f36b16/abstract-concepts/collatz-signed-gap-return-144-1440.md) impose different requirements. Here the width cutoff uses no square condition or stopping-time hypothesis. The first unrestricted test is to permit one actual vertex outside the two-band window and identify which side can restart a four-step joint inverse history.

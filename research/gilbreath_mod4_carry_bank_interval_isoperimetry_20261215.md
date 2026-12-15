# Consecutive outputs uniquely minimize a dyadic mod-4 Gilbreath carry bank

At any positive dyadic depth, take a fixed number of requested output addresses. For the standard bank of named signed-fold carry sites, an interval is the unique way (up to translation) to request that many outputs using the fewest distinct sites. The bank may be priced on unedited prime panels. The optimum is for *this address model*, not all mod-4 decoders and not the distribution of carry signs or the prime-2 wall.

Start from the atlas distinction between [named Rule 90 carries](https://github.com/eliottcassidy2000/abstract-structures/blob/75917d43bfa357263f5c021fe07c081862359a77/abstract-concepts/rule90-conjugate-clocks-and-arithmetic-carries.md) and arithmetic data that remain behind them. The [skipped-output result](https://github.com/eliottcassidy2000/math/blob/36475cab44cd11c0de184b8786861f671b634b66/research/weil_gilbreath_mod4_dyadic_stride_and_pair_carry_banks_20261215.md) already gives optimal spacing for two outputs, and costs for dyadic strides. The new optimization ranges over every finite subset of the integer output line.

## Statement and exact recurrence

For depth N=2^k, a finite output set A⊂Z and the set S(u) of binary submasks of u, the carry-site count is

    C_k(A)=sum_{0≤u<2^k} |A+S(u)|.

Different input rows count separately, and top-row reads are not included. Write f_k(m)=C_k([0,m−1]), f_k(0)=0. Then for every k≥1 and nonempty A,

    C_k(A) ≥ f_k(|A|),     equality iff A is an integer interval.

Put f_0(m)=m. For m>0, consecutive placement gives

    f_k(2n+1)=3f_(k−1)(n+1)+f_(k−1)(n)    (n≥0),
    f_k(2n)=3f_(k−1)(n)+f_(k−1)(n+1)      (n≥1).

For 32 outputs at depth 32 this certifies the known 1,520-site budget as optimal among *all* 32-address requests. It is not just a comparison with stride 2, which costs 1,896.

## Proof

Split A as 2E ∪ (2O+1). If the lowest submask bit is unavailable, parity classes remain separate. If it is available, the even class comes from E or O+1 and the odd class from E or O. Taking unions before adding the higher submask gives the exact identity

    C_k(A)=C_(k−1)(E)+C_(k−1)(O)
           +C_(k−1)(E∪O)+C_(k−1)(E∪(O+1)).

For an interval this proves the stated recurrences. Two properties of these numerical profiles are useful:

1. The increments a_j=f_k(j+1)−f_k(j) are positive, nonincreasing and satisfy a_j<2a_(j+1). Indeed if b_j are the increments at level k−1, then a_0=3b_0, a_(2n)=2b_n for n≥1, and a_(2n+1)=b_n+b_(n+1). The statements follow successively from b_j≥b_(j+1)>0 and b_j<2b_(j+1); the first ratio uses 3b_0<2(b_0+b_1). At level zero all increments are one.
2. For m≥2 one has f_k(m)<3f_(k−1)(m). At k=1, f_1(m)=2m+1. The recurrences are the same positive linear operator at each level; for m≥2 each expression includes a term at an argument at least two. This propagates the strict inequality (at argument one equality holds).

Now induct. For k=1, C_1(A)=2|A| plus the number of consecutive runs in A, establishing uniqueness directly. For k≥2 let f=f_(k−1), e=max(|E|,|O|), o=min(|E|,|O|), and m=e+o. If e>o the split and the lower-level optimum give

    C_k(A) ≥ 3f(e)+f(m−e).

As a function of the integer e this lower bound is concave by property 1, so its minimum over e>m/2 lies at one endpoint. The endpoint e=m is strictly worse than f_k(m) for m≥2 by property 2. For odd m=2n+1 the balanced endpoint e=n+1 equals f_k(m), so more unbalanced choices are strictly worse. For even m=2n the first unbalanced endpoint e=n+1 exceeds f_k(m) by 2a_n−a_(n−1)>0, using the increments of f. At the balanced split |E|=|O|=n≥1 each union has size at least n, and one must have size at least n+1: otherwise E=O=O+1, impossible for a nonempty finite set. This gives the even optimum.

Equality forces nonempty E,O to be intervals by induction. Translate A if necessary so the larger class in the odd case is E. In the odd balanced case both unions must equal E, so O is the interval E∩(E−1) of length one less. In the even case one union has size n, hence E=O or E=O+1, giving an interval in either case. Singletons are intervals directly.

**Independent finite check:** enumerate all nonempty A⊂{0,…,11} containing 0 with at most seven addresses. At k=1,…,5, the submask bitset unions give 7,430 comparisons to the appropriate interval, with exactly the 35 intervals attaining the minima. No part of the proof assumes any independence or randomness in the signs that fill these sites.

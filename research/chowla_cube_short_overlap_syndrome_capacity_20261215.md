# Short Chowla cube overlaps: exact number of extra parity checks

The [long-overlap rectangle](https://github.com/eliottcassidy2000/abstract-structures/blob/2601cf2d81267bd6976234df2bc4b7f381305731/abstract-concepts/chowla-two-cube-banks-one-error-rectangle.md) corrects one wrong cube return with a four-address parity when the common overlap is long. At shorter overlaps, the obstruction is not just the four endpoints: internal returns can share a syndrome. Here is the exact number of **arbitrary additional parity returns**, and a dyadic explanation of where those internal collisions persist. This does not bound the physical fan-in of the extra checks.

Keep the trusted pins for the Pascal gauge. Use fixed cube masks F,G from the [dyadic and odd banks](https://github.com/eliottcassidy2000/math/blob/ca5c77136b4c30eceeeb573587fcaf651d7c9801/research/chowla_tournament_two_cube_banks_sharp_span_20261215.md), h=(1+T)^s, f=F/h, g=G/h, and K=N−deg F−deg G+s≥0. The exact K base checks are g·u=f·v at the common addresses. For each base return form its syndrome column by clipping the reversed coefficient list of the opposite divided polynomial to the K available check positions.

Let n₀ be the number of zero columns and b the largest multiplicity among nonzero columns (zero if none). Then the exact minimum extra count r for correction of one wrong return, including an error on an extra check, is the least r satisfying

    n₀ ≤ 2^r−r−1,            b ≤ 2^r.

Indeed the r new checks extend each old syndrome by an r-bit label. Each appended read is a parity of named old reads, so the labels can be chosen arbitrarily and independently for each old coordinate. Errors on the extra returns have base syndrome zero and new syndrome the r unit vectors. Reserve those and zero in the base-zero class; distribute distinct new labels in every other class. This proves sufficiency and necessity. A general linear parity of orientations with trusted pins is, after subtracting the known pin part, already a linear parity of the old returns, by the full-rank reconstruction modulo h. Thus a different linear description does not evade the bound.

## Why internal collisions occur close to the short-window threshold

The dyadic divided polynomial is f=(1+T)^(2^s−1−s). Its coefficients are 1 exactly at indices whose bit mask is disjoint from s (Lucas). For s≥3, its largest gap between nonzero indices is s+1: the top used binary place yields the longest jump, and the omitted lower places sum to s. More generally if b_j are the increasing nonzero bit positions of 2^s−1−s, the consecutive exponent gaps are Δ_j=2^b_j−Σ_(i<j)2^b_i, each with multiplicity 2^(number of higher used bits). Its clipped windows contribute exactly Σ_j multiplicity·max(Δ_j−K,0) zero columns, since a zero window must fit strictly between two consecutive monomials.

Put P=2^ceil(log₂(s+1)). The zero-padded coefficient sequence agrees with a P-periodic word on the whole index interval [−s,2^s−1]. The reason is that within each period the last nonzero site is P−1−s, so the s sites before 0 and the s final sites are zeros even before padding. If K≥P and K+2^r P≤2^s+s, slide a K-window at steps P starting at −s. This gives 2^r+1 identical nonzero syndrome columns from that bank, so r extra checks cannot yet suffice. In particular for s≥5 a necessary condition for one extra check is K≥2^s+s−2P+1: if K<P, the windows instead can start at 0,P,2P and end within 0,…,2^s−1; they are equal and nonzero. Thus the effect is a genuinely internal periodic collision, not one of the endpoint duplicates.

## Exact finite thresholds

For the listed shortest odd-step banks in orders 2 through 8, the first K permitting the named number of extra parity returns is:

| s | one extra | two | three | four |
|---:|---:|---:|---:|---:|
| 2 | 3 | 2 | 0 | 0 |
| 3 | 6 | 3 | 2 | 0 |
| 4 | 7 | 4 | 3 | 2 |
| 5 | 22 | 8 | 5 | 3 |
| 6 | 55 | 39 | 9 | 6 |
| 7 | 120 | 104 | 72 | 10 |
| 8 | 233 | 201 | 137 | 11 |

For s=5 through 8 the necessary one-extra bound from the periodic word is exact for these banks. The finite thresholds are obtained by clipping both coefficient masks at each K; for reproducibility, the syndrome for coefficient list P and return i is the K-bit vector with bit t=P[i−t] (out-of-range zero), for i=0,…,K+deg(P)−1. At order 6, K=54 has a triple internal collision at origins 47,55,63 for the returns checked by f. At K=55 these turn into eight separate pairs, alongside the four cross-bank endpoint pairs. An endpoint-only repair need not address the internal pairs. These are bounds for returned bits, not a raw-root corruption reused across many cubes.

The [two-pin Hamming-bound comparison](https://github.com/eliottcassidy2000/math/blob/4cd71069d72866911167b2933957bd58672a12ed/research/chowla_order13_nonbasis_two_pin_optimal_code_20261215.md) suggests reserving error signatures explicitly, the [Rule-90 Pascal horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) supplies the repeated binary coefficients, and the endpoint rectangle note distinguishes physically short pool supports from arbitrary parity checks. No Chowla cancellation or arithmetic descent follows.

# Two consecutive Latin rows recover quadratic pressure distance at even order

The [odd-order Latin triple bank](https://github.com/eliottcassidy2000/abstract-structures/blob/7fc6527033a9ff384730c7bcde9a9824a5af4df0/abstract-concepts/nemenyi-latin-triple-banks-quadratic-distance.md) leaves one seam: doubling a difference is not a permutation of an even cyclic table. Pair two successive rows, not two copies of the same row.

**Theorem.** For n=3m with any m≥3, keep all binary pair reads. For d=3m−1+r across 4≤r≤m², exactly mr distinct triple reads are necessary and sufficient. For r=1,2,3 the optimum is instead d by the [first-band theorem](https://github.com/eliottcassidy2000/math/blob/da3303ee98965e3088ab5b84805004a581c01cb4/research/nemenyi-tournament-pair-bank-optimal-odd-loop-augmentation.md). In particular the full quadratic endpoint holds for every multiple of three from nine onward.

## Read two rows together

Index the three shores by Z/m. A matching for (a,c) takes (i,i+a,i+2a+c) for every i. Select the first r matchings in order by c first, then a within that row. Each vertex has degree r, triples are distinct, and mr is the singleton counting lower bound. In a whole row the AB and BC pair differences are each seen once. If m is even, an AC difference is seen twice or not at all according to its parity minus c. Every two consecutive full rows thus read every cross-shore pair exactly twice. After q complete rows and a partial row, the maximum codegree C is at most q+2: if q is even, the partial contributes at most two. If q is odd, a pair already hit twice in the unmatched row is skipped in the partial AC row, and a pair skipped there can gain at most two. AB and BC have bound q+1. For odd m the original C≤ceil(r/m) holds.

## Check the cuts

For a support of size k≤n/2, the triple report weight w and its complementary weight mr−w satisfy w≥kr−k(k−1)C and mr−w≥(m−k)r. These compare two marked lifts of the same tournament cut. If r≤3m−3, every non-singleton cut already gives enough pair reads: its smallest weight is 2(3m−2)=(3m−1)+(3m−3). Both singleton lifts have at least r triple reports. The constant all-one support gives mr≥d since r≥4.

If m is even, m≥4. For the remaining r≥3m−2≥2m we have C≤q+2≤2r/m. All supports with k≤m/2 therefore get at least r triple reports in both marked lifts. At k≥m/2+1, pair weight alone suffices, since (m/2+1)(5m/2−1)=5m²/4+2m−1≥m²+3m−1.

For odd m≥5 and r≥3m−2≥2m, C≤ceil(r/m)≤3r/(2m). All k≤floor(2m/3) get at least r in both lifts. Beyond that floor, the pair weight is at least 14m²/9≥m²+3m−1 for m≥7. At m=5 the first larger support size is 4, giving pair weight 44≥39. At m=3, r≤6 is already handled. For 7≤r≤9, size-two supports get at least 2r−6 in one lift and at least r in the other, and the pair weight of every support of size three through six is at least 18≥8+r. This proves the result. Exhaustive evaluation of nonzero binary differences for all r in the prescribed range verifies all targets at m=3,4,5,6.

## Structural links

- [The 1/8 wedge's signed CRT and multiplication-table rail](https://github.com/eliottcassidy2000/math/blob/4df80d48441e2083d57f4d6cf1750b3a45164f55/05-knowledge/results/research_continuation_map_20261208.md) motivates recording the phase at which a table loses a mark. In this construction the phase is the parity of c, and the second row restores the missing AC residue classes by literal disjoint support.
- The [two/three closure survey](https://github.com/eliottcassidy2000/math/blob/4df80d48441e2083d57f4d6cf1750b3a45164f55/05-knowledge/results/two_three_closure_golden_pentagon_20261206/SURVEY.md) distinguishes arithmetic defects from rebracketing. Here stacking different rows repairs the defect; reordering a single row cannot.
- The [even/odd dyadic descent atlas](https://github.com/eliottcassidy2000/math/blob/4df80d48441e2083d57f4d6cf1750b3a45164f55/05-knowledge/results/micro_macro_descent_atlas_20261205/README.md) motivates following both lifts after a scale step. Here the exact complement relation is mr−w; it does not imply a Collatz descent inequality.

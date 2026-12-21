# Exact all-width phase cover algorithm for both signed unit seam banks

Use [Gauss's interval closure theorem](https://github.com/eliottcassidy2000/math/blob/87b527707788857fbc56b8ce24257f1c14c1fdac/research/gauss-gilbreath-common-phase-seam-interval-frontier.md) and [Euler's exact eleven-site phase budget](https://github.com/eliottcassidy2000/math/blob/36a89f19d39707ce1caaaf8fc96083a926343601/research/euler-gilbreath-eleven-site-wheel-phase-budget.md).

A fixed phase usable for a sign and two seams a,b is usable for every seam between them. For slope s, each maximal usable interval has an independent shared CRT phase. Thus the least number of phases covering all n−1 seams of one sign is the greedy interval-cover number: at the leftmost uncovered seam a, take the largest b such that every prime wheel allows a,b simultaneously. If a itself is impossible the whole bank is impossible at that s. The greedy step is optimal because any cover of a must end at or before this b; replacing that first covering phase by the longest one cannot increase the number of further phases. A binary search on b suffices. The resulting partition is a certificate, and the corresponding greedy starting seams constitute a matching lower bound (no single phase can cover two of these marked starts).

For n>=7 a starting phase cannot cover seams of opposite signs. At p=3, if s=0, the union contains 0,±1 and is blocked. If s!=0, any seam outside the first six bonds gives at least three equally spaced sites of one color in the first seven sites, so that sign is already blocked. For seams among the first six bonds, direct enumeration of two signs and six seam locations (2*6*6 tests at s=1,2) proves the opposite-sign unions cover all three residues. This relies only on the first seven sites and applies to all greater widths. (The five-site case is exceptional and is deliberately not included.) The optimum for both signs is therefore the sum of the two greedy costs.

## Sharp finite frontiers

Every slope from 2 through 100,000 was screened, with early stop if the two-phase minimum had been reached. Entry q:s is the least slope requiring at most q phases on the whole signed bank. Omitted smaller budgets exceed 100,000; omitted intermediate budgets use the previous smaller q's slope; larger budgets use the last slope. No actual prime existence is presumed.

n | phase-budget breakpoints q:s
---|---
7 | 2:105, 3:15, 4:6
9 | 2:945, 3:105, 4:15
11 | 2:6930, 3:1365, 4:15
13 | 2:30030, 3:6930, 4:840, 5:210
15 | 3:30030, 4:840, 6:210
17 | 4:945, 5:840, 6:210
19 | 4:5565, 6:2310, 7:1365, 10:945
21 | 4:38115, 5:12705, 6:2310
23 | 4:66990, 6:21945

The eleven-site row reproduces Euler (2:6930,3:1365,4:15). The width-nine row differs from simply minimizing the two sign slopes separately: both signs use one common drift. At width 13, four phases cost 840, but five reduce it to 210; at width 19, the unusual seven- and ten-phase corners have slopes 1365 and 945. At width 23 fewer than six phases still works at 66990, while six permits 21945. All listed minima are exact for the wheel through 2n−2; higher primes cannot block one sign since its union has at most 2n−2 distinct offsets.

The precise optimal interval partitions at every breakpoint are in the following replay data:
```json
[{"n":7,"compressed":[{"q":2,"s":105,"a":[[0,5]],"b":[[0,5]]},{"q":3,"s":15,"a":[[0,5]],"b":[[0,4],[5,5]]},{"q":4,"s":6,"a":[[0,3],[4,5]],"b":[[0,2],[3,5]]}]},{"n":9,"compressed":[{"q":2,"s":945,"a":[[0,7]],"b":[[0,7]]},{"q":3,"s":105,"a":[[0,7]],"b":[[0,6],[7,7]]},{"q":4,"s":15,"a":[[0,5],[6,7]],"b":[[0,4],[5,7]]}]},{"n":11,"compressed":[{"q":2,"s":6930,"a":[[0,9]],"b":[[0,9]]},{"q":3,"s":1365,"a":[[0,9]],"b":[[0,8],[9,9]]},{"q":4,"s":15,"a":[[0,5],[6,9]],"b":[[0,4],[5,9]]}]},{"n":13,"compressed":[{"q":2,"s":30030,"a":[[0,11]],"b":[[0,11]]},{"q":3,"s":6930,"a":[[0,11]],"b":[[0,10],[11,11]]},{"q":4,"s":840,"a":[[0,7],[8,11]],"b":[[0,6],[7,11]]},{"q":5,"s":210,"a":[[0,5],[6,11]],"b":[[0,4],[5,10],[11,11]]}]},{"n":15,"compressed":[{"q":3,"s":30030,"a":[[0,12],[13,13]],"b":[[0,13]]},{"q":4,"s":840,"a":[[0,7],[8,13]],"b":[[0,6],[7,13]]},{"q":6,"s":210,"a":[[0,5],[6,11],[12,13]],"b":[[0,4],[5,10],[11,13]]}]},{"n":17,"compressed":[{"q":4,"s":945,"a":[[0,8],[9,15]],"b":[[0,8],[9,15]]},{"q":5,"s":840,"a":[[0,7],[8,15]],"b":[[0,6],[7,14],[15,15]]},{"q":6,"s":210,"a":[[0,5],[6,11],[12,15]],"b":[[0,4],[5,10],[11,15]]}]},{"n":19,"compressed":[{"q":4,"s":5565,"a":[[0,8],[9,17]],"b":[[0,8],[9,17]]},{"q":6,"s":2310,"a":[[0,6],[7,14],[15,17]],"b":[[0,7],[8,15],[16,17]]},{"q":7,"s":1365,"a":[[0,4],[5,10],[11,16],[17,17]],"b":[[0,5],[6,11],[12,17]]},{"q":10,"s":945,"a":[[0,3],[4,7],[8,11],[12,15],[16,17]],"b":[[0,2],[3,6],[7,10],[11,14],[15,17]]}]},{"n":21,"compressed":[{"q":4,"s":38115,"a":[[0,10],[11,19]],"b":[[0,11],[12,19]]},{"q":5,"s":12705,"a":[[0,8],[9,18],[19,19]],"b":[[0,9],[10,19]]},{"q":6,"s":2310,"a":[[0,6],[7,14],[15,19]],"b":[[0,7],[8,15],[16,19]]}]},{"n":23,"compressed":[{"q":4,"s":66990,"a":[[0,10],[11,21]],"b":[[0,10],[11,21]]},{"q":6,"s":21945,"a":[[0,6],[7,14],[15,21]],"b":[[0,7],[8,15],[16,21]]}]}]
```
Proof-level algorithm: for p odd prime<=2n−2, s mod p and sign e, precompute mask M[p,s,e,j] of phases not in {-2(s i+e b_i(j)):i=0,...,n−1}. Test a,b by checking M[p,s,e,a] & M[p,s,e,b] nonempty at each p. Greedy longest-prefix tests are equivalent to the interval cover by the argument above. CRT supplies a phase for each chosen interval, independently of the other intervals.

The [whole-fibre common scale repair](https://github.com/eliottcassidy2000/math/blob/3efb691801d5f2b76a29320ca2b0f87a157e75dd/research/shannon-gilbreath-both-orientations-common-phase-minimum-scale.md) trades a third scale factor for a single shared phase; this result holds the scale at one and prices the missing phase registers. The [Moore unequal-shore carry game](https://github.com/eliottcassidy2000/math/blob/e74e21d007a8124bb181d4e9bbbe4ba9c535f3b4/research/moore57-unequal-shore-adaptive-carry-exact-all-errors.md) and [Gilbreath common two-shore seam](https://github.com/eliottcassidy2000/math/blob/89db49a3bb7d0146b8ad1097cfd745b84847324d/research/gauss-gilbreath-two-column-source-inverse-and-sharp-all-width-bound.md) likewise isolate a named resource on two shores. This is exact local admissibility; separate consecutive-prime realization remains conditional in general.

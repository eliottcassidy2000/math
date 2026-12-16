# At 3617 a second minimum cannot use just one invading coset

At p=3617, equal filler/scale, the [disjoint minimum](https://github.com/eliottcassidy2000/math/blob/1016206065fbb6a3594bc91590e5e0876d7e1612/research/gilbreath-full-continuations-multiplicative-tiling-exact-minimum-helly.md#addendum-the-disjoint-minimum-at-3617-is-unique-on-the-wheel) consists of the 452 tiles in step-log coset 3 modulo 8, excluding the step −6 whose complete tile belongs to the prefix. We rule out every different 451-tile covering bank supported on this coset plus just one other coset. This allows overlap; it makes no uniqueness claim for banks that invoke two or more other cosets, or that omit the reference coset entirely.

Write e_j for the log of the unique factor in {1,...,8} with log residue j mod 8, for generator 3. In order,
```
e = (0,1,18,19,36,2085,54,2055).
```
Let B be the reference step bank. It has one branch per quotient index z in Z/452 except the dropped tile. In output lane j the prefix counts are (1,3,2,1,2,4,2,1). In particular in lanes j=0,3,7 the only prefix address is the dropped tile's. Each removed step from B loses one *required* address in each of these three lanes.

Suppose a second bank removes k reference steps with quotient-index set R and admits k new steps. No new zero step or copy of the dropped tile is possible: it covers none of the k required coordinates in lane 0, and each other new tile covers at most one there. If the new steps all have the same residue c≠3, let X be their quotient-index set. In output lane j, the output quotient indices from X are translated from those of base steps by
```
s_j(c) = (c+e_((j-c) mod 8)−3−e_((j-3) mod 8))/8.
```
The numerator is divisible by 8. In the three full-demand lanes we must have X+s_j=R, since both sides have k elements. Thus X is invariant under the two shift differences. The gcd of those differences with 452, in order c=0,1,2,4,5,6,7, is 1,2,2,1,1,1,1. Gcd one forces X empty or all 452, and k≤451 rules out the latter.

For c=1,2 a nonempty proper X would have to be one parity class, of size 226. But s_2−s_0 is odd for both (−253 and −3 respectively). Lane 2 therefore misses all 226 removed marks. That lane has just one extra prefix address besides the dropped tile, so it cannot hide the loss. This eliminates the remaining two cosets.

The computation uses only three exact lanes and one imperfect lane, and the gcd mechanism concerns supports rather than linearized coverage. It gives a necessary condition on a genuinely overlapping minimum, not a proof that one exists or that these wheels come from consecutive primes.

# Exact arbitrary-error and erasure budgets at folded Gilbreath row 160

Use the same six feasible folded words as the [two-lie audit](https://github.com/eliottcassidy2000/math/blob/2351e6bc1c8a26da74b8804a181f9db67a8dcf45/research/gilbreath-two-lie-banks-complementary-plane-obstruction.md) and [three-lie audit](https://github.com/eliottcassidy2000/math/blob/ff1fdab5cec277ffd01e20f9ac4d777023b42294/research/gilbreath-folded-three-lie-exact-golay-shortening.md). The six inputs are affinely independent. Thus any partition of the six words can be read by a physical XOR of the original flags, up to a known constant (a linear functional on the differences from one base word extends to the original space).

For t unknown wrong answers and e flagged erasures, put d=2t+e+1. In the fixed physical-XOR model with separately returned coordinates, write d=6k+r (0≤r<6). The minimum bank size is
```
10k + b_r,    (b_0,b_1,b_2,b_3,b_4,b_5) = (0,3,4,6,7,9).
```
This covers arbitrary t,e, not just the six previously studied small distances. At row165 the two words instead require exactly d reads. This is a finite decision problem for supplied folded languages, not a prime-2 wall bound.

## Sharp count and physical constructions

A read partitions the six labels; a balanced partition separates at most nine unordered pairs, out of fifteen. A bank of length n with pair distance at least d therefore has 9n≥15d. If d is odd, at most nine pairs can have odd Hamming distance, since odd distances are exactly between the two parity classes of the returned words. At least six pairs have even distance ≥d+1, so 9n≥15d+6. The ceiling of the relevant bound is exactly the stated table.

For distance six, read all ten unordered balanced cuts of the six labels. Each pair is separated six times, and concatenation adds distances. For the five positive remainders use, respectively:
1. Six different three-bit labels;
2. Six different even four-bit labels;
3. Six words of the binary simplex code of dimension three, punctured once;
4. Six words of that unpunctured seven-coordinate simplex code (columns are all seven nonzero vectors);
5. The ten balanced cuts with any one coordinate dropped.

Every column in these constructions is a partition and hence a physical XOR on this particular source language. Error/erasure equivalence follows from distance: after e erasures, two radius-t balls are disjoint iff every pair still has distance >2t; if a pair violates the threshold, erase differing coordinates first and distribute the surviving disagreements between the two candidates.

## When the optimum is forced

At d=6k the lower bound is attained with no pair or per-column slack. Every cut must be balanced, and every pair is separated exactly 6k times. The incidence matrix of the ten balanced cuts has Gram matrix 4I+5J: each cut contains nine pair edges, while two different cuts have exactly five common pair edges. The matrix has independent columns over the rationals. Hence the only optimum, up to read-order and complementing any read, uses each balanced cut exactly k times.

At d=6k+5 the odd-distance bound is likewise tight. Both parity classes have three labels, all cross-class pairs are at d, and all within-class pairs at d+1. Append the parity partition itself. The result is the unique complete bank at distance 6k+6 by the preceding argument. The original optimum is therefore exactly k+1 copies of each balanced cut with one copy of its parity cut deleted. Conversely any one deletion from that complete bank is optimal. This classifies the optimum in these two residue classes without a code catalogue or any assumption that the whole ambient Boolean space must be decoded.

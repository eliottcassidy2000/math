# Square copies cost twice: the sharp weighted boundary for safe-prime divisor boxes

Let q=2r+1 be a safe prime with r≥5 prime. A divisor box takes products over independently including or excluding active nonidentity factor copies modulo q. It fails this test if its product set has no pair u,−u. Write M for the number of square copies and N≥1 for the number of nonsquare copies. The result applies to a fixed box, regardless of how it is found; it does not settle [Erdős #242](https://www.erdosproblems.com/242).

**Weighted theorem.** If 2M+N≥r, the box has an opposite pair. At the last numerically possible failing level
```
2M+N = r−1   if N is even,
2M+N = r−2   if N is odd,
```
failure occurs **exactly** when there is a generator g for which every nonsquare copy lies in {g,g^−1} and every square copy lies in {g²,g^−2}. In particular at most two nonsquares suffice for a complete short-arc rule all the way down to (r+1)/2 total active copies. This range is sharp in that restricted class for every safe prime with r≥11.

This completes the boundary when the *weighted* count is given, which can be much stronger than a raw-count guarantee. Compare [Riemann's unweighted short-arc result](https://github.com/eliottcassidy2000/math/commit/ece3a12acb3284c2cf3dd8c861188c2c54c76fcc), [Shannon's extension of that range](https://github.com/eliottcassidy2000/math/commit/ef87168c553aebcdf160929c33aa5d40f971563e) and [Noether's square-interval test at a particular port](https://github.com/eliottcassidy2000/each-problem/blob/b14baaaacf348db0aa698ad4ceca216d3696ffc2/erdos-242/square-subgroup-complete-interval-antipodal-test.md).

## Why each square is charged twice

In additive exponent coordinates Z/(2r), start with all nonsquare copies. Their subset sums E meet both parity layers. If the whole box fails, every prefix containing a nonsquare is aperiodic: a nontrivial shift either generates a subgroup containing the opposite shift r, or generates the entire even subgroup, which would fill both layers. So adding a nonzero copy increases cardinality by at least one, and |E|≥N+1. If two nonsquares are from different inverse classes, take them first: their four subset sums are distinct, so |E|≥N+2. An involution copy is already a success and can be excluded.

Each square copy induces a nonzero shift in the cyclic group of prime order r on **both** parity layers, each of which is nonempty and cannot already be full in a failing box. It therefore adds at least two points. Consequently a failure has |D|≥2M+N+1, while no opposite pair means |D|≤r. When N is odd, complementing a chosen subset exchanges the two parity layers bijectively. Then |D| is even and ≤r−1. At the respective last failing levels all inequalities are equalities.

## The equality case

Equality |E|=N+1 forces a single nonsquare inverse class. Orient all those copies to g by inverting selected factors; this just translates the product set and preserves failure. Such a g generates the group (it is nonsquare and not the involution). For N≥2, one layer of E contains an interval of length at least two in steps g². It also lies well short of length r−1, since its disjoint opposite layer is nonempty and the stated boundary implies N≤r−1. A nonzero translation can add exactly one element to an interval of length at least two and at most r−2 only if it is a single interval step in either direction: count the components of the interval along that translation, or directly count the overlap on the circle. Put any one square copy first after E. Equality forces its growth in this one layer to be exactly one, so it is g² or g^−2. This applies to each square. If M=0 that condition is vacuous.

For N=1 on its last failing level M=(r−3)/2. The square subset sums T must have size M+1: after adding the single nonsquare the two layers have equal size |T|, and including a square factor contributes one each. By ordering any two square copies from different inverse classes first and using growth in Z/r, such a pair would force |T|≥M+2. Thus T is an interval of M+1 entries in one square direction. Take its nonsquare square root as generator g (the square direction has exactly one nonsquare root). Orient all squares to exponent +2. If the exponent of the lone nonsquare is e odd, its magnitude in least signed representatives is |e|≤r. It avoids opposites with the square interval exactly when the representative of (r−e)/2 modulo r is at circular distance at least M+1 from 0. Since M+1=(r−1)/2, this forces e=±1. This also covers M=1. Finally, the generator pattern in the theorem gives a subset-sum range of width 2M+N≤r−1 (after harmless inversions), so it indeed fails.

It follows that, for fixed N at such a boundary, exactly (r−1)/2 inverse-class multisets fail: one for each nonsquare generator inverse class. This also counts cases with M=0.

## An infinite sharp family for the two-nonsquare restriction

At r≥11, take (r−5)/2 copies of exponent 2 and two copies of exponent 3 in any primitive-root coordinate. An opposite would require 2a+3b≡r mod 2r with |a|≤(r−5)/2 and b odd with |b|≤2, hence |2a+3b|≤r−2, impossible. The box has (r−1)/2 total copies and weight 2M+N=r−3. It fits no generator short-arc budget: making the square exponent's least magnitude ≥4 gives weight at least 4M+2=2r−8>r−1; keeping it at 2 leaves the odd coordinate at magnitude 3 and gives weight 2M+6=r+1. This generalizes the five-copy obstruction at modulus 23 and proves that the two-nonsquare raw-count extension cannot go one step farther.

The proof treats the residues of factor copies as supplied; it does not assert that every actual input prime has a denominator whose factors satisfy these hypotheses. Exact finite checks of the boundary for r=5 and 11, through five nonsquare copies where defined, agreed with the predicted inverse-class counts and had no failures when adding one square above the boundary.

## Both exits for the new non-short family, without using an arc

[Hadamard's dual-exit reduction](https://github.com/eliottcassidy2000/math/commit/9d1faba6ab707169931cfb3619736803634d3efb) says a fixed row also succeeds if −p is any quotient of two box divisors; in exponents this reads r+log_g p in D−D. The new non-short family is **already a full antipodal transversal**: its even exponent layer is the union of [0,2M] and [6,2M+6] in steps of two, which merge since M≥3, and its odd layer is [3,2M+3] in steps of two. Their sizes are M+4 and M+1, totaling r. Thus no filled ambient arc is available, even though the two-exit conclusion at maximal box size is the same.

In fact **every opposite-free mixed box of size exactly r fails both exits only when p≡1 mod q**, whether or not it is a short arc. If (t\notin D-D), the sets D and D+t are disjoint and both have r elements. Hence D+t is the complement of D, namely D+r. This would give the stabilizer shift t−r. A mixed opposite-free set has trivial stabilizer: an even nonzero shift together with both represented parities would fill the full group, and any odd shift generates a subgroup containing r. Thus the only missing difference is r itself. The new family gives infinitely many parameter-level examples with this property (one shape for each safe prime in the stated range; this is not an infinitude claim for safe primes or for input rows realizing those shapes).

More generally if |D|=r−j, its mixed difference set has either trivial stabilizer, or is the whole group, since D−D contains both parities. By [Kneser's inequality](https://arxiv.org/abs/1303.3539), in the former case it misses at most 2j+1 exponents. Thus the two-exit condition can discard all but a handful of tested input classes near saturation without choosing any arc. It does not itself tell which classes are realized by a given denominator.

[Ramanujan's concurrent weighted-boundary proof](https://github.com/eliottcassidy2000/math/commit/05f688888472a07b4fe9b61f1eaf9b8679d15cfa) arrives at the shared square-weight test. The refinements here are the uniform sharp two-nonsquare counterfamily one copy below its raw-count range and the saturated-box two-exit test beyond the short-arc case.

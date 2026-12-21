# Exact multi-vertex split and missing-pair count for wheel languages

The [dynamic wheel-language factorization](https://github.com/eliottcassidy2000/math/blob/f4274594106a7bd766eb93ea14a3286310af884a/research/gilbreath-single-vertex-language-cut-exact-dynamic-factorization.md) uses a one-vertex cut as a sufficient split signal. A wider cut also admits an exact test using only its named vertex subsets. It detects full Cartesian cuts missed by merging identical incoming or outgoing signatures, and counts the *distinct missing word pairs* even if splitting is not justified.

## Exact cut calculation

Use a trimmed layered labeled graph, and a cut vertex register W of width w. For each distinct prefix word u let A(u) be the subset of W it reaches. For each distinct suffix word v let B(v) be the subset of W from which it can end at a terminal. Nonempty masks suffice on both sides. Let L(A) and R(B) be the numbers of distinct words giving each mask. These counts need not equal the corresponding number of paths.

The missing prefix–suffix count is exactly
```
missing = sum_A L(A) Z(W\A),
Z(S) = sum_(B subset S) R(B).
```
Proof: the pair (u,v) can be concatenated iff its two masks intersect. A forbidden suffix therefore has its entire B mask contained in the complement of A. Grouping distinct words by masks counts every forbidden pair once. The number of accepted words is (sum L)(sum R)−missing. In particular, **merge all cut vertices into a single one iff missing=0**: that merge creates exactly the Cartesian closure, and the equality certifies that it adds no words. If missing>0 a concrete obstruction follows by keeping a prefix example for one contributing A and a suffix example for a contributing B disjoint from it.

Compute L by forward subset propagation, counting words, not paths: from a reachable mask and one next label, its next mask is uniquely the union of matching next states. Different previous words or different appended symbols give different extended words, even when their masks coincide, so add their counts. Apply the same algorithm backwards to get R. After those tables are formed, a lower subset-zeta transform takes O(w 2^w) arithmetic operations; for a sparse support simply test all supported mask pairs, and stop at the first obstruction if only factorization matters. Counting needs integer arithmetic appropriate to the word counts. The complexity statement is for the *cut test after mask propagation*, not a guarantee that subset propagation is small or feasible at the 2,359-state peak of the [2,909 wheel replay](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md).

## Minimal explicit witness to the extra split mechanism

Take three cut vertices, three prefix labels p12,p23,p13, and three suffix labels s12,s23,s13. Each label is incident exactly with its named two vertices. Incoming signatures are distinct, and outgoing signatures are distinct, so checking equality of either signature leaves three cut vertices. No one cut vertex sees all three prefixes or all three suffixes. Nevertheless all nine word pairs occur, because every pair of two-subsets of a three-set intersects. The full-rectangle test therefore licenses an exact split that the singleton test misses.

For comparison, add a single new prefix reaching just vertex 1. Only its pair with s23 is missing. A global join guard which merely counts the total states, or the size of the marginal supports, cannot identify that particular forbidden pair.

Checked the formula against direct pair enumeration for all nonempty support pairs on cut widths 1,2,3 using nonuniform positive word weights (16,179 weighted support pairs). This deliberately tests shared cut masks where multiple paths can realize one word.

## Archive links

* [The named shared-index arithmetic tensor](https://github.com/eliottcassidy2000/math/blob/f09153776de0e061a213953250e9bf752b50e83c/research/weil-odd-prime-gilbreath-two-apex-lucas-carry-tensor.md) motivates keeping the cut vertices as physical contraction indices. The cut here contracts by Boolean OR of AND, not by summing all paths.
* [The divisor-board zeta transform](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-floor-carry-to-tagged-divisor-shores.md) has the same incidence transform: count all compatible indexed entries without erasing their provenance. Here the complement turns it into an exact defect read.
* [The synchronized observer](https://github.com/eliottcassidy2000/math/blob/08c29596c9132649b8f6dfd491e71b8c072a2d14/research/euler-gilbreath-boundary-history-pair-language.md) uses distinct histories when several hidden paths give one observed word. That distinction is exactly why path-weighting would not give the present defect.

This is a reusable exact split test and counterexample extractor. It does not claim a new lower wheel cutoff or a uniform bound on the arithmetic input.

# Every toric atlas size has a sharp contact threshold

This extends [the minimum valuation-atlas criterion](./kaczynski_habiro_minimal_many_weight_valuation_charts_20261211.md) and Euler's sharp 4d-6 threshold for needing all d-1 charts (seminar message 1796960340.512129). It is an exact finite toric result, not a claim about an analytic Habiro atlas.

For d>=2 and 1<=k<d, let m(d,k) be the shortest list of nonzero weights modulo d, of total weight zero, whose multiweight comparison ideal needs at least k monomial valuation charts. Then:

* If 2k<=d, m(d,k)=2k.
* If 2k>d, put r=d-1-k and g=d/gcd(d,6). The answer is 6k-2d if the closed integer interval [r(r+1), r(d-r-1)] contains a multiple of g, and 6k-2d+1 otherwise.

For instance the thresholds at d=7 are 2,4,6,10,17,22. The one extra contact at k=5 is forced by the zero-sum lattice, not by the real slope geometry. The formula includes k=d-1, which gives 4d-6 (and the d=2 case gives two).

## Counting the contacts of disjoint witnesses

The minimum number of charts equals the maximum number of disjoint open witness intervals U_i. Each chosen interval takes its two marked contacts at positions i,i+1 of the sorted list: both endpoint weights belong to U_i. Consecutive chosen intervals cannot share a contact. Hence m>=2k.

For each chosen interval, take the block of consecutive integers from its left contact weight to its right contact weight. These k blocks are disjoint inside {1,...,d-1}. Call a join tight if the right contact weight of the first block is exactly one below the left contact weight of the second. Any other join uses at least one unused integer between blocks, so there are at least 2k-d tight joins. A tight join forces both facing extensions to have denominator at least two: their positive reciprocals must sum to at most one. Thus the last contact of the first pair must have an extra following copy, and the first contact of the second pair an extra preceding copy. These are two distinct unmarked contacts between the marked pairs. Different joins use different contacts. Therefore

    m >= 2k+2 max(0,2k-d).

When 2k>d and equality holds, the integer block count is tight as well: every chosen block is a singleton, the first and last weights are 1 and d-1, and there is exactly one unused integer in every nontight gap. There are r unused weights, all in [2,d-2] and no two adjacent. All contacts are exhausted by the marked pairs and the two extra contacts at every tight join. In particular the multiplicity at each occupied weight is two plus the number of occupied neighbors. Conversely this multiplicity assignment works: use the interior corner splitting each multiplicity into 1+left-neighbor contacts to the left and 1+right-neighbor contacts to the right. At a tight join the two facing extensions now both equal 1/2, so the open intervals just touch; at a gap of two they each have length one and again just touch.

## Imposing the invariant sheet

If 2k<=d, start with the sorted list (1,1,3,3,...,2k-1,2k-1). Raise its contacts by a nondecreasing list of integers in [0,d-2k]. This keeps the consecutive pairs at distance at least two from each other, so there are k disjoint witness intervals even if a pair splits internally. Every integer total increase from 0 to 2k(d-2k) is possible: take a constant increment everywhere and raise a final block by one. If d=2k the original total 2k^2 is already divisible by d. Otherwise the available increase is at least d-1, and some choice balances the total.

If 2k>d, start with every weight occupied and give it the just-proved multiplicity two plus the number of occupied neighbors. Its total weight is d(2d-3). Deleting one isolated interior weight h drops its four copies and one copy at each of its two neighbors, subtracting 6h in all. With r nonadjacent holes these losses add. Thus the equality construction balances exactly when the hole sum is divisible by g=d/gcd(d,6). If the sorted holes are h_i=2i+e_i (1<=i<=r), the e_i are nondecreasing integers in [0,d-2-2r]. This represents every sum between r(r+1) and r(d-r-1), again by constant increment plus a final block. If the interval has no admissible sum, equality is impossible by the contact-count rigidity. One extra contact of the missing nonzero residue balances the list and preserves all k disjoint witnesses: choose an internal corner in each old occupied run, and if that run gained the extra contact put it on either side, shrinking only the corresponding extension. If the added contact occupies a former hole, all those internal corners and their extensions stay valid.

A finite enumeration of sorted zero-sum lists checked every reached minimum for d<=9 and lengths up to 18. The argument, rather than enumeration, covers all d, all k and all possible real monomial slope charts.

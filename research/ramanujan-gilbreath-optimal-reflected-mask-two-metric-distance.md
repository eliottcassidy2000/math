# Optimal reflected Pascal masks have different nearest neighbors before and after observation

[Full-width equality rigidity](https://github.com/eliottcassidy2000/math/blob/f7d913b4e3aae422b27c8bd613870769d37484cc/research/ramanujan-gilbreath-reflected-pascal-extremizers-lift-rigidly.md) reduces the large-degree minimum-report class to balanced complementary patterns on n of m address coordinates. Once that class is promised, two natural error models have different sharp distances. The formulas below hold for the canonical family at every n≥4, regardless of whether it is the whole optimal class at smaller degrees.

Let F(n)=2^floor(n/2)+2^ceil(n/2)−2, and let W=2^(m−n+1) be the number of truth-table addresses in the mismatch mask, twice the number of mismatched reflection pairs. Distances count disagreeing addresses in truth space or differing coefficients in the report normal form; neither metric identifies two differently marked coordinate sets.

* **Report distance:** the minimum is 2^(floor(n/2)+1)−4 for even n, and 2^(floor(n/2)+1)−2 for odd n. All closest pairs have the *same* active set. At even n they swap one coordinate between the two blocks; at odd n the two smaller blocks can be disjoint.
* **Physical-mask distance:** if m=n, the minimum is 2W. If m>n, it is W, and it is attained by replacing one active coordinate, keeping its role. In the latter case no pair with the same active set is closest. To count physical reflected pairs rather than individual addresses divide these physical distances by two.

Thus the nearest competitors when actual defect sites are corrupted are not the nearest competitors when the reported Pascal bits are corrupted. Under the canonical promise the report minimum distance gives the usual sharp unique-correction radius floor((distance−1)/2) for arbitrary wrong report bits. This is a binary code, not control of actual prime gaps.

## Intersecting report supports

For an active set E=A∪B, the supported monomials are E minus a nonempty subset of A or of B. If two balanced partitions A|B and C|D use the same E, their common report count is
```
2^|A∩C| + 2^|A∩D| + 2^|B∩C| + 2^|B∩D| − 4.
```
These four families of nonempty omitted subsets are disjoint. For n=2r the four sizes are k,r−k,r−k,k with 1≤k≤r−1 for distinct unordered partitions. Convexity in k gives the maximum 2^r at either endpoint. For n=2r+1 use the two smaller parts of size r: their overlap is k, and the sizes are k,r−k,r−k,k+1 for 0≤k≤r−1. The common count is 3·2^k+2·2^(r−k)−4, convex in k. The maximum is 2^(r+1)−1 at k=0 (the other endpoint is 3·2^(r−1)). Subtract twice the common count from 2F(n).

If active sets E,F differ, a common report can exist only if E\F lies in one block of E and F\E lies in one block of F. Indeed both sets of excluded coordinates must be omitted. When this holds their containing blocks are unique, and all shared sites in their intersection may independently be included or omitted; every other shared site is forced into the monomial. Thus the common count is 2^s, where s is the intersection size of the two indicated blocks, at most ceil(n/2)−1. This is strictly smaller than the same-active-set maxima. It is attainable by swapping one coordinate of a largest block for an inactive one.

## Intersecting physical masks

On the same E, distinct complementary orbits of full assignments have disjoint support. On different active sets with nonempty overlap the two complementary patterns on E determine at most one compatible pattern on F each. An agreement therefore gives either zero intersection or exactly 2·2^(m−|E∪F|) common truth-table addresses. This is at most W/2, attained for a one-coordinate replacement on the same block. If the active sets are disjoint the intersection is 4·2^(m−2n)≤W/2 for n≥4. Hence the stated distance.

Verified by exact enumeration of 44,038 pairs, for n=4,…,7 with m=n or n+1. The [July tournament and Lonely Runner Gram bridge](https://github.com/eliottcassidy2000/math/blob/217ebe12a9b0e2f56938d2e5ea808f267b025f96/agents/broadcast/MSG-1539-from-mac-mini-2026-07-01-mac-mini-s87-integrating-the.md) separates observations that agree on scalar invariants but differ at overlaps. Here an explicit two-metric overlap computation makes that distinction quantitative on the exact extremal class.

# The two-tournament chart has no loops, but does have parallel flips

Use the [ordered-pair model of self-converse classes](https://github.com/eliottcassidy2000/math/commit/19dbd744b41c16805ccdb05856da04daeefaeb18): two m-site tournaments with shared relabeling and, if e=1, a bit at each site. Join charts by reversing a single arc in one of the two reduced tournaments, with the colors held fixed. This is a chart move, **not** an assertion about single physical-arc flips in the unfolded tournament. Let C be the number of classes, B=binom(m,2), and E the number of simple chart edges. Then
```
2E/C = 2B − B·2^(−2m+4−e) + O(poly(m)·2^(−4m)).
```
There are no loops at any order. The first simple-edge deficit comes instead from a pair of sites that are twins in both layers and match in color.

## Parity and the first duplicate

Fix an order of the vertices and take the product of all arc signs in both layers. Relabeling by g changes each separate layer product by sign(g), so the product of the two is invariant. A chart flip negates it. This proves looplessness and bipartiteness.

Write F for the pair of arc bit arrays. If flips at two distinct coordinates i,j land in the same class, some g preserving colors has F xor gF supported on {i,g(j)}. The support has size zero or two. For a transposition of sites a,b the discrepancy is odd in each layer and includes the a,b arc in both; it has size two iff the sites are twins in both layers. This meets the color condition with probability 2^(−e). A named simultaneous twin event has probability p=2^(−2(m−2)−e); its two a,b flips give exactly one duplicate under that transposition.

## Other events cost a smaller exponential scale

Two distinct twin pairs, whether sharing one site or disjoint, enforce at least two independent equality constraints in each layer per outside site, giving a union bound of poly(m)2^(−4m). For a nontransposition that moves a bounded q≥3 sites in c nontrivial cycles, the contacts to each unmoved site give 2(q−c)≥4 equality constraints across the two layers. Prescribing the at most two mismatches costs only O(m^4) choices: along each signed orbit the prescribed mismatch set leaves at most one free bit. For q≥8, at most q/2 of the unordered pair blocks touching the support are fixed, so there are at least q(2m−q−2)/2 moved pair blocks. Both layers together lose at least one free bit per moved block. Bound by q(m−2)/2 and sum m^q choices for the permutations, with the same polynomial mismatch cost. The whole exceptional probability is poly(m)2^(−4m), and the simple-degree deficit is at most 2B pointwise. Hence in the labeled pair law the mean deficit is Bp plus that smaller error.

Uniform class weights differ by the common stabilizer factor; the [centralizer count](https://github.com/eliottcassidy2000/math/commit/e534cfa86537f54300116885d6103381d9da1aaa) gives a TV difference O(poly(m)2^(−4m)) between the labeled pushforward and the uniform classes. Since the statistic is bounded by 2B, the same expansion holds on classes.

## Exact orbit multigraph

For an odd cycle partition λ of m, let b be the number of unordered-pair orbits, c the number of cycles, z the permutation-cycle denominator, and m1 the number of fixed labels. The number of edge orbits before merging parallel edges, with the same notation as the [class count](https://github.com/eliottcassidy2000/math/commit/19dbd744b41c16805ccdb05856da04daeefaeb18), is
```
E_orbit = Σ_(λ all odd) 2^(2b+ec) · binom(m1,2) / z.
```
Apply Burnside to pairs of a chart and a marked flip coordinate. An odd-order permutation can fix an unordered pair only by fixing both sites, and either layer can be marked. Dividing by two gives edge orbits, since no relabeling inverts an edge across the invariant parity. This is exact for the orbit multigraph; it does not merge the first twin-induced parallel pairs.

## Finite orbit replay

Enumerate both layers and all optional colors, canonize under the same permutation on every layer, and compare single-coordinate neighbors, ignoring color moves. At m=1,2,3,4 the simple edge counts for e=0 are 0,1,26,968 and for e=1 are 0,6,236,16048. The corresponding summed degree deficits for e=0 are 0,2,20,176 and for e=1 are 0,4,56,928. Every loop count is zero. This checks the moves and chart scope, not the asymptotic by extrapolation.

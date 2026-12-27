# First regular score-fiber distance collision at the sixth weight

**Proved and replayed.** The first odd order where two regular references agree through distance five and differ at distance six is 9. A single directed-triangle reversal suffices. The split cannot come from the number of edge-disjoint triangle pairs: that number is fixed by their common fourth coefficient. It comes from directed six-cycles, or equivalently from the sixth sign trace once the fourth trace agrees.

## Universal sixth weight and trace law

Use the [score-fiber distance enumerator](https://github.com/eliottcassidy2000/each-problem/commit/bd1d9e67b998a412b17770a6d2b5a550a8f769c1): the coefficient w_j counts balanced oriented arc subsets of size j. Let c_j count directed simple cycles; let o_i count unordered pairs of distinct directed triangles with intersection size i. Cycles of length 2 or less do not exist. A balanced six-arc subset is either a six-cycle or two arc-disjoint directed triangles; the union of two such triangles determines the pair, since they share at most one site. Then
```
w₄=c₄, w₅=c₅, w₆=c₆+binom(c₃,2)−o₂.
```
The exact [triangle-overlap trace identity](https://github.com/eliottcassidy2000/each-problem/commit/7f00585e5ad1b450e2794b29b8bbc0720fab0832) gives tr(A⁴)=4o₂; also tr(A⁴)=4c₄ (no repeated vertex can occur in a length-four closed walk). Thus o₂=w₄. In a regular tournament c₅+2c₄ depends only on n.

Write A for zero-one adjacency, n=2m+1. The [length-six repeat formula](https://github.com/eliottcassidy2000/each-problem/commit/28f9d3273be1bbcc0cfdc42adbb94f694376bf61) is tr(A⁶)=6c₆+3c₃+6(o₁+o₂). Every vertex belongs to r=m(m+1)/2 triangles: its out-shore has m sites with total outdegree m² and binom(m,2) arcs spent internally, leaving r arcs to the in-shore. Hence o₁+2o₂=n binom(r,2), and
```
w₆=tr(A⁶)/6 − c₃/2 + binom(c₃,2) − n binom(r,2).
```
In particular all four triangle-pair intersection bins agree whenever two regular references have the same w₄. With S=A−Aᵀ, on the constant line A acts by m and on the orthogonal complement by (S−I)/2. A common w₄ fixes tr(S⁴) by expansion of tr(A⁴); regularity fixes tr(S²) and odd skew traces vanish. Therefore a pair tying w₄ satisfies
```
Δ w₆ = Δ tr(A⁶)/6 = Δ tr(S⁶)/384.
```

## Smallest pair, with one named move

On names 0,…,8, let bit j of row mask a_i say i→j. The two row arrays are
```
390,212,184,99,201,275,293,360,30
390,116,184,99,201,401,293,330,30
```
They differ exactly by reversing triangle {1,5,7}. In lexicographic pair-bit convention bit 1 for i→j (i<j), their masks are 56250578371 and 58398055875. Both have row sums 4. The simple cycle counts c₃,c₄,c₅,c₆ are (30,72,180,330) and (30,72,180,333); their two-triangle contribution is 363 each. Direct enumeration of every subset of at most six of the 36 arcs, testing zero incidence imbalance, returned
```
1,0,0,30,72,180,693
1,0,0,30,72,180,696
```
There are 1,947,792 six-arc subsets per board. An independent rooted-cycle recursion chooses the least vertex as start, extends the path by unused larger labels, and counts each return of the prescribed length. At orders 3 and 5 all regular references have identical enumerators, and at order 7 the three possibilities have distinct w₄, by the linked exact score-fiber census. There are no regular even-order tournaments. This makes order 9 minimal.

## Infinite propagation

Blow up both boards by the same regular s-site tournament for any odd s. On fiber-constant vectors the new sign matrix acts by sS; on fiber-zero-sum vectors it is a direct sum of copies of the common fiber matrix. This is the block split of the [cospectral founder inflation](https://github.com/eliottcassidy2000/each-problem/commit/2ff4d2eec1b111475a4c071e7b262d6456a12e3a), now applied to founders whose fourth, but not sixth, traces agree. Thus w₄ and w₅ still agree at order 9s, while the sixth-shell gap is exactly 3s⁶. The inflation is not claimed to be a single triangle reversal.

Archive lenses: [the early score-code palindrome](https://github.com/eliottcassidy2000/math/commit/fe2b9b250bb45008c7d9d2570e4f202f08493d8d) keeps track of distances rather than spectral moments; [Fibonacci products versus Hamilton ranks](https://github.com/eliottcassidy2000/math/commit/f42617cfeebff39f59bc3d995f187786b3d8fd5a) motivates distinguishing a spectral identity for one observable from arbitrary Hamilton prediction; [spectators and shared arcs](https://github.com/eliottcassidy2000/math/commit/dad92633c6bc1be6e2501a5c9802a6ad3dbc7ea0) separates literal pair intersections from averages. Only that named shared-arc distinction transfers here.

## Seventh weight: first failure even for full cospectrality

Let d₃₄ count vertex-disjoint directed triangle–quadrangle pairs, e₃₄ count pairs sharing at least one arc, and b₃₄ count balanced unions of an arc-disjoint triangle and quadrangle sharing two vertices (count each **union** once). Then for any tournament
```
w₇ = tr(A⁷)/7 + d₃₄ − e₃₄ − b₃₄.
```
A balanced seven-arc subset is a seven-cycle or the union of arc-disjoint cycles of lengths 3 and 4. The latter decomposition is unique if the cycles share at most one site. They cannot share three sites without sharing an arc: a four-cycle on three triangle sites uses at least two arcs on those sites. If they share two sites x,y and no arc, the quadrangle must separate x,y by two edges in both directions, because either arc between x and y already appears in the triangle. The triangle uses paths of lengths one and two. Pairing the two x→y paths with the two y→x paths can be done exactly two ways, with component lengths 3 and 4 either way. Thus duplicate unions are precisely the b₃₄ term. This gives w₇=c₇+c₃c₄−e₃₄−b₃₄.

On the other hand, the degree-seven term of det(I−zA) is −c₇+d₃₄: a permutation in that support consists either of a seven-cycle or of disjoint cycles of lengths 3 and 4. Expanding −log det(I−zA) gives tr(A⁷)/7=c₇+c₃c₄−d₃₄, proving the formula.

Use the already certified [cospectral nine-site triangle flip](https://github.com/eliottcassidy2000/each-problem/commit/1e7c0d36e663e0cfb8a097fd9f67ca33fb486613), with out-neighbor row arrays
```
156,105,58,480,202,337,389,294,23
154,108,57,480,202,337,389,294,23
```
Their sign spectra coincide, and because they are regular so do their adjacency spectra. Both have initial weights (1,0,0,30,74,176,691), as also follows from the lower-weight trace relations. At weight seven,
```
                         c₇  d₃₄  e₃₄  b₃₄  w₇
first reference         473  256  568  140  1985
second reference        471  254  572  137  1982
```
Cycle enumeration and explicit union deduplication give the table. Independent zero-imbalance subset enumeration checked all 8,347,680 seven-arc subsets per board and reproduced both counts. By the lower-weight relations, weight seven is the first failure of spectral determination for any regular reference. Order nine is minimal for it by the lower-order score-fiber census. Here it is not enough to count only pairs with a shared edge: the double-decomposition count and vertex-disjoint count also enter the exact spectral correction.

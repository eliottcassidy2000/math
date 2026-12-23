# Exact complement duality of optimal clock blocks, first branching at five

Cycle 149/223, 000082 title only, independent pure combinatorics. Extend [080's figurate bulk slope](https://github.com/eliottcassidy2000/math/commit/2155792b8cc0806d8023921e45e96ba648766c09) and [081's triangular-budget grammar](https://github.com/eliottcassidy2000/math/commit/c90dd654590152be432fc5bf872b02e132cb8125).

For o+1=T_h+r, 0<r<h+1, set L=h+1 and mu=h-1+r/L. At exact optimal mean mu the cycle-lemma maximal cut returns after exactly L positions (unique maximizing prefix length), hence yields a cyclic succession of length-L blocks. Each block w has sum Lmu, every prefix at most its length times mu, and increments <=1. All digits are between 0 and 2h-1, since the first is <=h-1 and increments <=1. The last is >=h (compare prefix length L-1 to total). Any pair of these blocks automatically glues with increments <=1 at the seam. Their local Ferrers constraints depend only on adjacent pairs: for start i in the first block, last term at distance L-1-i is strictly positive because last digit >=h; by nonincreasing increments all earlier terms are positive. The first term at the third block is already nonpositive, since its starting digit <=h-1 and the distance >=h+2. Thus the optimizing prefix ends somewhere in the second block, possibly at its beginning or end. The exact optimal cyclic language is this finite directed block graph. For p not divisible by L, the word may be repeated to a multiple of L before applying the classification without changing its mean or local constraints.

**Exact complement duality.** Graphs at r and L-r are isomorphic by reflecting each block separately and complementing digits at 2h-1, WITHOUT reversing the order of the blocks. This maps allowable vertices to allowable vertices. Put P_w(i)=sum_(j<i)(w_j-mu)<=0. For reflected block w' and mean mu'=2h-1-mu, P_w'(L-i)=P_w(i). An endpoint j in the next block v, from starting i in w, has prefix length L+s, s=j-i. Its Ferrers sum equals
    (T_h+r) - c_r(s) + P_v(j)-P_w(i),
    c_r(s)=s(s+1)/2 - sr/L.
The reflected start L-i and endpoint L-j still lie in the same two respective blocks, and c_(L-r)(-s)=c_r(s). Consequently existence of a prefix reaching the required threshold is preserved for every internal start. At i=0 threshold is attained at the next block start by its fixed total, so no separate seam condition. This proves exact edge-by-edge isomorphism. Global reversal is NOT in general the right operation: e.g. the arrow 1233->2223 at h3,r1 does not transform to an arrow with reversed block order. This is a true marked duality.

## First three-to-five branching
h=2 (L3): r1 has sole block112, r2 sole122. h=3 (L4): r1 blocks1233,2223; r2 blocks1234,2233,2323; r3 blocks2234,2333. In each case directed graph is total forward order with loops, so only constant sequences of a single block can be cyclic.
h=4 (L5): for every interior r, there are exactly five block vertices. Three isolated recurrent loops plus one recurrent complete 2x2 component. The five vertices and their recurrent components:
- r=1: {22345} {23344,32344} {23434} {33334}
- r=2: {23345,32345} {23444} {33344} {33434}
- r=3: {23445,23454} {33345} {33444} {34344}
- r=4: {23455} {33445,33454} {34345} {34444}
At the two-vertex component the block choices are entirely free. Since mean denominator five, exact mean words must have length 5m, and the maximum-cut phase is unique modulo five: two cuts at same centered height differ by a multiple of five. Thus total on named sites is exactly 5(3+2^m), with no optimal-mean words at other lengths. This is a genuine discrete 3->5 (three rigid to one branching) transition in a new recursive symmetry structure. It does not prove the claimed analogous Moore/Fermat conjectures.

Complete finite enumeration for all interior r through h8:
- h=2, r=1: 1 vertices, 1 directed edges, largest recurrent SCC 1, 1 recurrent SCCs.
- h=2, r=2: 1 vertices, 1 directed edges, largest recurrent SCC 1, 1 recurrent SCCs.
- h=3, r=1: 2 vertices, 3 directed edges, largest recurrent SCC 1, 2 recurrent SCCs.
- h=3, r=2: 3 vertices, 6 directed edges, largest recurrent SCC 1, 3 recurrent SCCs.
- h=3, r=3: 2 vertices, 3 directed edges, largest recurrent SCC 1, 2 recurrent SCCs.
- h=4, r=1: 5 vertices, 16 directed edges, largest recurrent SCC 2, 4 recurrent SCCs.
- h=4, r=2: 5 vertices, 16 directed edges, largest recurrent SCC 2, 4 recurrent SCCs.
- h=4, r=3: 5 vertices, 16 directed edges, largest recurrent SCC 2, 4 recurrent SCCs.
- h=4, r=4: 5 vertices, 16 directed edges, largest recurrent SCC 2, 4 recurrent SCCs.
- h=5, r=1: 13 vertices, 96 directed edges, largest recurrent SCC 3, 7 recurrent SCCs.
- h=5, r=2: 13 vertices, 91 directed edges, largest recurrent SCC 3, 9 recurrent SCCs.
- h=5, r=3: 16 vertices, 131 directed edges, largest recurrent SCC 4, 13 recurrent SCCs.
- h=5, r=4: 13 vertices, 91 directed edges, largest recurrent SCC 3, 9 recurrent SCCs.
- h=5, r=5: 13 vertices, 96 directed edges, largest recurrent SCC 3, 7 recurrent SCCs.
- h=6, r=1: 35 vertices, 610 directed edges, largest recurrent SCC 6, 15 recurrent SCCs.
- h=6, r=2: 35 vertices, 599 directed edges, largest recurrent SCC 6, 17 recurrent SCCs.
- h=6, r=3: 35 vertices, 597 directed edges, largest recurrent SCC 6, 19 recurrent SCCs.
- h=6, r=4: 35 vertices, 597 directed edges, largest recurrent SCC 6, 19 recurrent SCCs.
- h=6, r=5: 35 vertices, 599 directed edges, largest recurrent SCC 6, 17 recurrent SCCs.
- h=6, r=6: 35 vertices, 610 directed edges, largest recurrent SCC 6, 15 recurrent SCCs.
- h=7, r=1: 100 vertices, 4529 directed edges, largest recurrent SCC 14, 27 recurrent SCCs.
- h=7, r=2: 103 vertices, 4741 directed edges, largest recurrent SCC 12, 37 recurrent SCCs.
- h=7, r=3: 100 vertices, 4387 directed edges, largest recurrent SCC 10, 41 recurrent SCCs.
- h=7, r=4: 119 vertices, 5919 directed edges, largest recurrent SCC 9, 59 recurrent SCCs.
- h=7, r=5: 100 vertices, 4387 directed edges, largest recurrent SCC 10, 41 recurrent SCCs.
- h=7, r=6: 103 vertices, 4741 directed edges, largest recurrent SCC 12, 37 recurrent SCCs.
- h=7, r=7: 100 vertices, 4529 directed edges, largest recurrent SCC 14, 27 recurrent SCCs.
- h=8, r=1: 300 vertices, 37520 directed edges, largest recurrent SCC 32, 57 recurrent SCCs.
- h=8, r=2: 300 vertices, 37022 directed edges, largest recurrent SCC 24, 73 recurrent SCCs.
- h=8, r=3: 313 vertices, 39708 directed edges, largest recurrent SCC 21, 95 recurrent SCCs.
- h=8, r=4: 300 vertices, 36520 directed edges, largest recurrent SCC 21, 93 recurrent SCCs.
- h=8, r=5: 300 vertices, 36520 directed edges, largest recurrent SCC 21, 93 recurrent SCCs.
- h=8, r=6: 313 vertices, 39708 directed edges, largest recurrent SCC 21, 95 recurrent SCCs.
- h=8, r=7: 300 vertices, 37022 directed edges, largest recurrent SCC 24, 73 recurrent SCCs.
- h=8, r=8: 300 vertices, 37520 directed edges, largest recurrent SCC 32, 57 recurrent SCCs.
Replay: enumerate L nonnegative digits with sum (h-1)L+r, prefix sum * L <= target sum * prefix length, next <= previous+1; bitwise reflection maps all words. For each ordered pair concatenate them and calculate F at every start of first block using all remaining terms of concatenation. Include edge iff all F>=T_h+r; extract SCCs by forward and reverse DFS. All 819718 ordered-pair complement tests h2..8 agreed, independent of the algebraic proof. Counts include possible one-way inter-SCC transfers, which are excluded from recurrent optimal cycles.

Archive roots: [LRC complementary time reversal and SC observers](https://github.com/eliottcassidy2000/math/commit/8b9b12251840a963f8da42b0834874a26bac4b9d), [dual Ferrers dilation](https://github.com/eliottcassidy2000/math/commit/d857c822efc0ac64fc77f01397fecaaeee9cc9c6), [compositional fivefold local reverse](https://github.com/eliottcassidy2000/math/commit/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63). The exact new feature is blockwise complement commuting with global concatenation rather than reversing it. Pure bulk clocks, no cryptographic construction and no general Fermat/Pollock assertion.

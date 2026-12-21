# Closest-coclique hexagons: twelve possible opposite-overlap triples

All statements are conditional on a degree-57 Moore graph with maximum cocliques of size 400. Combine [the overlap congruence and bipartiteness](https://github.com/eliottcassidy2000/math/blob/51a8530654f7b69e5f2c621207a3d738a07280bc/research/lagrange-moore-closest-coclique-graph-bipartite-mod15.md), [the earlier hexagon gap](https://github.com/eliottcassidy2000/math/blob/0ddc56c6729552de9d15eabfe24af82cbb9dfe84/research/hardy-moore-closest-cocliques-hexagon-diagonal-gap.md), and [the 57 minimum positive mass](https://github.com/eliottcassidy2000/math/blob/3aeba680e5ab23799d9f0658c5407f059270a520/research/hadamard-moore-endpoint-minimum-integral-mass.md). Every six-cycle of closest companions has each opposite overlap in **{238,253,268,283,298}**. Up to ordering, only twelve triples remain after three exact tests. None is asserted realizable.

Use indicators C_0,…,C_5 in cyclic order; put `a_i=|C_i∩C_(i+3)|` for i=0,1,2. Edges overlap in 343, distance-two pairs in 295, and a_i≡13 mod 15. The Hamming triangle inequality along three edges gives a_i≥229 and therefore a_i≥238. Every integer zero-sum combination of coclique indicators is in the −8 eigenspace, so its squared norm is either zero or at least 114.

**Individual test.** The alternating combination on the four consecutive positions `i,i+1,i+2,i+3` has squared norm `722−2a_i` (three edge terms, two distance-two terms and the opposite term). It is nonzero since a_i≤343. Hence a_i≤304 and the mod-15 law lowers the cap to 298.

**Pair test.** The difference of the two opposite-pair sums `(C_i+C_(i+3))−(C_j+C_(j+3))` has squared norm `2(a_i+a_j)−952`. If zero, dot the equality with either endpoint on one side to obtain a_i=a_j=238. Otherwise the norm bound and congruence give a_i+a_j≥536.

**Triple test.** The alternating sum of all six indicators has squared norm `1824−2Σa_i`. It cannot be zero by the individual cap (the zero case in the earlier calculation forces all three opposite overlaps to be 304). Thus their sum is at most 855, and its residue 9 mod 15 lowers the cap to 849.

The resulting twelve sorted triples are
```
238 238 238    238 238 298    238 298 298
253 283 283    253 283 298    253 298 298
268 268 268    268 268 283    268 268 298
268 283 283    268 283 298    283 283 283
```
The paired equality at 238 really is a pointwise agreement of two multiplicity lists, not just equality of their support sizes. The global zero alternating-triple branch is ruled out.

```js
const S=[238,253,268,283,298], T=[];
for(const a of S)for(const b of S)for(const c of S)
 if(a<=b&&b<=c&&a+b+c<=849&&[a+b,a+c,b+c].every(x=>x===476||x>=536))T.push([a,b,c]);
if(T.length!==12)throw Error("diagonal census");
```

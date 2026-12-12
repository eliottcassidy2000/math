# A 40-label random palette keeps 64.965% of every Darby shift-cone edge

2026-12-12. [Littlewood's full-information obstruction](erdos592-darby-shift-cone-full-information-edge-capacity.md) bounds any uniform triangle-free edge retention on the actual Darby graph by √2−3/4≈0.664214, using the shift cones in that graph. On an isolated shift cone the earlier independent-spoke construction yields (√5−1)/2≈0.618034. The following explicit threshold palette raises the isolated-cone lower bound to **426691/656800≈0.64965134**, uniformly in the cone size. It is not a palette on the whole Darby graph.

## Label threshold instead of independent spokes

Give each shift-graph index i an independent random label X_i; the shift vertices are the ordered pairs (i,j), i<j. A spoke to (i,j) is missing exactly when X_i−X_j exceeds a common threshold. Retain every base edge except one whose two spokes are retained. This is triangle-free in every outcome: the shift graph is triangle-free, and each triangle through the apex has at least one deleted edge by construction.

Let m be the probability a specified spoke is missing, and b the probability the two spokes at a specified base edge are both missing. The spoke and base survival probabilities are 1−m and 2m−b respectively. The correlation comes from the shared pivot in a shift edge (i,j)–(j,k), not from an independent choice for each spoke.

For uniform labels on [0,1], using threshold h∈[0,1/2] gives
`m=(1−h)^2/2, b=(1−2h)^3/6.`
The first is a triangle area. For the second, two ordered gaps each greater than h leave an ordered simplex of side 1−2h. The unique crossing of the two survival probabilities maximizes their minimum: spokes become more available as h increases and base survival decreases. The crossing is the root of 8h³−3h²−12h+2=0 in [0,1/2], h≈0.1629140204, with uniform survival ≈0.6496435314. This is optimal only within that single continuous threshold family.

## Exact finite choices, including an 89–34 echo

Use independent integer labels in {0,…,q−1} and mark a spoke missing iff X_i−X_j≥k. Write x=q−k and z=max(q−2k,0). Counting weakly ordered translated triples gives
`m=x(x+1)/(2q²), b=z(z+1)(z+2)/(6q³).`
For q=40, the numerators of the two survival probabilities over 40³ are (41560,41604) at k=7, and (42880,39640) at k=8. Choose one common threshold k=7 with probability 810/821, and k=8 otherwise. This equalizes the marginals at exactly 426691/656800. The threshold is a shared random setting, not a separate coin per vertex.

For q=89, at k=15 the spoke and base numerators over 89³ are **457994 and 457960**, a gap of exactly **34**. Mixing k=14 with probability 17/8152 and k=15 otherwise closes that gap, giving 41948917/64571992≈0.64964570. This is an exact numerical echo of the [89 Golay fiber and its 55|34 split](../05-knowledge/results/lagrange_golay_89_mathieu_centroid_prime_torsion_seam_20261212.md); the threshold palette counts label triples, not code errors. The 40-label choice above is slightly better than this 89-label version. [Hardy's later four-color palette](../05-knowledge/results/hardy_darby_shift_cone_sharper_full_information_capacity_20261212.md) is better than both (over 65.08%).

The missing-spoke process needs all three labels on an adjacent pair of shift vertices, but never needs the length or internal complexity of the actual ordinal vertices used to realize that cone. Across overlapping cones a spoke in one may be a base edge in another, or its endpoint roles may change. The proof says nothing about compatible choices there. Even on an isolated cone the gap to [Littlewood's sharpened upper bound](erdos592-darby-hilbert-neutral-pivot-edge-bound.md) remains: approximately [0.64965134, 0.65909091]. Neither endpoint is asserted as the exact capacity.

## Exact small-label replay

```js
function numerators(q,k){
 let m=0,b=0;
 for(let x=0;x<q;x++)for(let y=0;y<q;y++)if(x-y>=k){
  m++;
  for(let z=0;z<q;z++)b+=+(y-z>=k);
 }
 return [q*(q*q-m),2*q*m-b];
}
for(const [q,k,r] of [[40,7,[41560,41604]],[40,8,[42880,39640]],[89,14,[451319,467589]],[89,15,[457994,457960]]]){
 if(numerators(q,k).join()!==r.join())throw Error([q,k]);
}
if(810*41560+11*42880!==810*41604+11*39640)throw Error("40 mix");
if(17*451319+8135*457994!==17*467589+8135*457960)throw Error("89 mix");
```

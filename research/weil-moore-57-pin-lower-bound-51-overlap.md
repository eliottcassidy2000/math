# A hypothetical degree-57 Moore guard needs at least 51 imposed pins

This is conditional only on the existence of the graph. It improves the [spectral 41-pin lower bound](https://github.com/eliottcassidy2000/math/blob/5ce0de0f94f7e17dadea089f062298c8c9513176/research/ramanujan_moore_57_ferrers_spectral_pin_lower_bound.md) by tracking shared deletion stars. It does not assert a matching upper bound, an observation cost, or an application to the twelve actual sextic slots. Compare the [exact degree-seven result](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md).

Let k=m+u≤50, with m independent moved vertices and u unchanged pins outside the deleted closed stars (discard redundant pins). The graph has n=3250 vertices, degree d=57, girth five; two distinct nonadjacent vertices have exactly one common neighbor. Write t for the number surviving and t0=n−58m−u. For each vertex z adjacent to c(z)≥2 moved pins, count c(z)−1 excess incidences in its deletion. Their total S is t−t0. Every pair of moved vertices is accounted for exactly once by these neighbor blocks, so S≥m−1 if m>0: sum binom(c(z),2)=binom(m,2), and binom(c,2)≤m(c−1)/2.

## Each duplicate deletion returns degree to the residual graph

A surviving vertex has exactly one neighbor in each moved star, namely its unique common neighbor with that moved vertex. Thus it loses m neighbors to these stars *before* merging duplicates. At z with multiplicity c(z), its c(z) selected neighbors are deleted. A moved pin adjacent to z deletes no other neighbor of z by triangle-freeness; any other moved star deletes at most one neighbor of z. Even counting all unchanged pins, z therefore has at least d−k surviving neighbors. Each contributes c(z)−1 to duplicate-star corrections. At a surviving vertex these corrections add exactly, since they group the m deletions by their actual neighbor. Also the u unchanged pins can be adjacent to at most ud surviving vertices counted with multiplicity. The minimum remaining degree is at least d−k≥7; its average degree is at least
```
B_local = d−k + ((d−k) S + u(t−d))/t.
```
The independent spectral bound is B_spec=−8+t/50, by decomposing the indicator of survivors on the constant vector and its perpendicular. Here A²+A=56I+J, giving least eigenvalue −8.

## A length-three endpoint cap

In a girth-five graph two distinct simple three-edge paths with the same ordered endpoints cannot share an internal vertex (equality in the same internal position gives a 4-cycle; equality in opposite positions gives a triangle). If there is no hexagon there is at most one such path, and adjacency of the endpoints is also forbidden. The number of oriented paths is at most t(t−1−D) for average degree D. Conversely choose a uniform oriented edge, then take two uniform nonbacktracking steps. The oriented edge marginal stays uniform; entropy is log(tD)+2 sum_v d_v log(d_v−1)/(tD). Since x log(x−1) is convex for x≥2, the number of oriented paths is at least tD(D−1)². All these paths are simple. Thus a hexagon-free graph requires D((D−1)²+1)≤t−1. Every hexagon found is induced by girth five.

For B=max(B_local,B_spec), exact integer arithmetic leaves only the 15 possibilities k=m=50, 399≤t≤413. In those S≤63. Let ℓ be the maximum neighbor block size on moved pins. If 2≤ℓ<m, fix a largest block. Every pair linking it to its complement belongs to an outside block containing exactly one vertex of the largest block, so costs one unit of S there. Hence S≥ℓ−1+ℓ(m−ℓ)≥2m−3=97. The exceptional cases therefore all have the moved pins adjacent to one common center.

In this clustered case, the seven unselected neighbors of the center and all 56 of their distance-two descendants per neighbor survive. No descendant can belong to two branches by girth five. Between the descendant sets of any two remaining branches is a perfect matching: the unique common neighbor of a descendant and the other branch center is in that other branch, and the reverse map is inverse. Take two distinct matching edges and both branch centers. They form a hexagon. Thus even the remaining clustered case fails, giving the stated lower bound.

## Exact scalar replay

```js
let checked=0, exceptional=[];
for(let k=0;k<=50;k++)for(let m=0;m<=k;m++){
 const u=k-m,t0=3250-58*m-u;
 for(let t=t0+Math.max(0,m-1);t<=3250-k;t++){
  checked++;
  const a0=(57-k)*(2*t-t0)+u*(t-57), a1=t-400;
  const [a,b]=(50*a0>=t*a1?[a0,t]:[a1,50]).map(BigInt);
  if(a*((a-b)**2n+b*b)<=BigInt(t-1)*b**3n) exceptional.push([k,m,t]);
 }
}
if(checked!==1240201 || exceptional.length!==15 ||
   exceptional.some(([k,m,t],i)=>k!==50||m!==50||t!==399+i))throw Error("scalar replay");
```

The reusable mechanisms are the marked overlap budget (a merge of deletion stars returns degree rather than just vertices), entropy of an exact local transport (here the stationary edge law), and a pinned small witness (two branch centers and two matching edges), rather than a density argument for an unrelated input. For Gilbreath this distinguishes a repeated dependency address from independent deleted feeds; the Moore local uniqueness, spectral inequality and matching geometry are not established for the prime triangle and imply no prime run bound.

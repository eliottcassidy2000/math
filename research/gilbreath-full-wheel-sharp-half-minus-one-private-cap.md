# Sharp half-minus-one upper bound for indispensable full-mask arms

On the width-eight alternating/full stem, no inclusion-minimal full-continuation wheel obstruction at any prime p>8 can use more than **(p−3)/2** arms. The bound is attained at infinitely many primes by the [fixed-ratio quadratic construction](https://github.com/eliottcassidy2000/math/blob/6cd88daec099c2667c96a65ef59daa3e47a823c7e/research/gilbreath-fixed-ratio-quadratic-full-private-bank-density.md). For example at p=241 the known interval narrows to 116–119; no exact maximum at that particular prime follows.

## One multiplier bank is enough to reach half

Let N=p−1, S be the set of r nonzero marks, and P one named private hole per mark. The bipartite incidence between S and P is a matching. Put D_j=jS∩P. The number of edges of **one fixed multiplier** j from Sᶜ to Pᶜ is exactly
```
N−2r+|D_j|.
```
In particular take j=2. For h∈D₂ its owner is h/2. Privacy gives h∉S (multiplier 1 would hit h from a different owner). Also 2h∉P (multiplier 4 would give the same owner a second named hole). Thus h↦(h,2h) injects D₂ into the unused edges of multiplier 2, giving N−2r≥0. This geometric-progression argument works even without a special stem, and avoids spending leftover edges in unrelated multiplier banks.

## Equality would force the old stem into a contradiction

Assume r=N/2. The capacities of the leftover multiplier banks then equal |D_j| individually. Use just three of the pairwise-disjoint route banks in the [mixed-multiplier construction](https://github.com/eliottcassidy2000/math/blob/5b93f0e1d683c408f08c6487088613a1d72bb878/research/gilbreath-width8-private-holes-mixed-multiplier-deficit.md):
```
multiplier 2: D₂ ≥ 2D₂ + 2D₆ + D₈,
multiplier 4: D₄ ≥ D₁ + D₂ + D₃ + D₄ + D₆,
multiplier 1: D₁ ≥ D₄ + 2D₆ + 2D₈.
```
The symbols here denote cardinalities. For completeness a route (j,i,t) with i,t≠j and it=jk sends h∈D_j to an unused k-edge (h/i,th/j). Its two endpoints are unused by privacy. Two routes in the same bank are disjoint whenever one of iJ/I or jI/i is a stencil integer, since a collision would make one owner hit the other's named hole. The three displayed rows follow from the source's banks 2,4,1; the finite check below verifies them exactly.

The first row forces D₂,D₆,D₈ empty, the second forces D₁,D₃ empty, and the third forces D₄ empty. Since S and P are half the group, jS=Pᶜ for j=1,2,3,4,6,8. In particular S=Pᶜ and S is invariant under multiplication by 2 and 3. The only available private multipliers for each mark s∈S are now 5 and 7; exactly one of 5s,7s lies in P. Consequently S cannot contain any triple (s,5s,7s) with s nonzero.

All nonzero prefix residues are in S since they cannot be chosen private holes. If the full middle gap F=C+5K is a unit, the recentered prefix contains the complete tile −F{1,…,8}; in particular it contains a prohibited triple. If F=0 but K≠0, the recentered alternating block visits among others 5K,14K,36K (its steps are −4K,−5K before recentering). Invariance under 2 and 3 now puts K and 7K in S as well as the visited 5K. This is again prohibited. Finally F=K=0 gives C=0 and all continuation marks zero, so there is no obstruction. This proves strict inequality and hence r≤(p−3)/2.

```js
const R=[
 [2,[[2,1,4],[2,4,1],[6,3,4],[6,4,3],[8,4,4]]],
 [4,[[1,2,2],[2,1,8],[3,2,6],[4,2,8],[6,3,8]]],
 [1,[[4,2,2],[6,2,3],[6,3,2],[8,2,4],[8,4,2]]]
],letter=(a,b)=>a%b===0&&a/b>=1&&a/b<=8;
for(const [k,L] of R)for(let n=0;n<L.length;n++){
 const [j,i,t]=L[n];if(j===i||j===t||i*t!==j*k)throw Error('route');
 for(let m=0;m<n;m++){
  const [J,I]=L[m];if(!letter(i*J,I)&&!letter(j*I,i))throw Error('collision');
 }
}
```
The bound is about synthetic residue unions, not consecutive primes or the Gilbreath conjecture.

## Width-independent consequence

The one-bank injection only uses the multipliers 1,2,4. Therefore for every full width b≥4 and prime p>b, a minimal full-block obstruction has r≤(p−1)/2, with any prefix. There is no error term in b. This strengthens the general-width [near-half estimate](https://github.com/eliottcassidy2000/math/blob/2e817b6beac669c7c68002f723b57d585a3459c4/research/gilbreath-full-wheels-general-width-near-half-arity.md).

For any b≥8, the same banks 1,2,4 are still available; at equality they still force D₁=0 even though additional private multipliers may exist. Thus S=Pᶜ. If the fixed prefix includes a complete translated full tile relative to the seam (as it does when its last width-b block is full and has nonzero gap mod p), that whole tile lies in S. Its own mark would then have no edge into P, contrary to having a named private hole. So r≤(p−3)/2 in this wider unit-final-gap setting. For width larger than eight and a vanishing final gap, this argument only gives half.

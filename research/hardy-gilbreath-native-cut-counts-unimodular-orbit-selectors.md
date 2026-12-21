# Native cut multiplicity does not compress in uniform difference menus

[Parmenides’s single-hole rank classification](https://github.com/eliottcassidy2000/abstract-structures/blob/050349e4d19f9de0599a7a500784e742502802c4/abstract-concepts/gilbreath-single-hole-exact-seam-past-first-third.md) permits many Boolean merges. But ask for *exactly the original number of compatible raw middles per word pair*, not just membership. Then **no reduction is possible**, for every finite uniform menu and both lengths ≥2.

Let M⊂Z be finite with minimum 0 and maximum D after translation, and let W_j be the binary matrix of length-j words by raw starts in M (a one means the word has at least one realizing path from that start). For left and right lengths a,b≥2, the native count matrix is C=W_a W_bᵀ. It counts middle labels, not paths. An arbitrary fresh unweighted port contributes a 0–1 rectangle to this exact count matrix. The minimum number of such ports is |M|.

More precisely:
- For an asymmetric menu M≠D−M, C has |M| nonzero Smith factors, all 1.
- For a symmetric menu, its nonzero Smith factors are one 2 per reflected pair, plus a single 1 if the midpoint belongs to M.

## A unimodular minor from the original two-letter words

Translation normalizes the minimum to zero. The trivial singleton works directly; assume D>0. The word (z,D) is supported exactly at the retained sites in {z,D−z}, since the second difference D forces the intermediate to be an endpoint. Take one such selector for every retained reflection orbit, using a retained representative even if its reflection is missing. Appending zeros to any word preserves precisely its start set, so the same rows are available on both shores.

If M is asymmetric, fix b₀ in (D−M) minus M. For each retained pair s<t=D−s, add the row (t,b₀). It reads at s but not at t: a first difference t forces a move from s to D or from t to 0 respectively, and b₀ is available from D but not 0. At any more central orbit whose lesser address is >s, the maximum first difference is strictly less than t. So the added rows give a triangular matrix with unit diagonal on the reflection contrasts.

In detail, subtract one mate's column from the other for every retained pair. Put the unchanged columns first and the difference columns last. On the chosen rows, the orbit selectors give an identity block and zero on every difference column. Restricted to the difference columns, the added rows are lower triangular in increasing s with diagonal ±1. This builds a square minor of determinant ±1. Hence on either shore there is an integer unimodular row transform taking W_j to a matrix whose first |M| rows form the identity, and whose remaining rows vanish: move the minor to the top, invert it integrally, and subtract integer multiples from all other rows. Independently doing this on both shores transforms C to an identity with zero padding. In particular each rank-one unweighted rectangle can supply at most one of the |M| required rational ranks. The native |M| ports attain the bound.

If M is symmetric, reflected starts have identical languages at every length, by reflection of realizing paths. Collapse W_j to distinct orbit columns and retain the multiplicity 1 or 2 in a diagonal middle matrix. The orbit-selector rows are already an identity. Thus the diagonal multiplicities are the Smith factors. For the unweighted width lower bound, the count cell between the two selectors of each orbit requires as many distinct ports as the orbit has sites. Cross-cells between different orbit selectors are zero, so no port can contribute to two of those diagonal cells. Summing gives |M| again (the rational rank by itself misses the factor of two on paired sites).

## Why this matters at the hole boundary

For one off-center hole the Boolean width can fall close to D/2. The exactly counted native tensor still needs D ports and has integral rank D, even in the same board at the same cut. No arbitrary fresh redraw can preserve those counts with fewer ports. If weights are allowed, the symmetric case does compress by representing each pair with one port of weight two; the asymmetric rank obstruction is unchanged. This is an exact integer seam distinction rather than a count of paths or a result about the folded full wheel.

The [2×3 private-selector theorem](https://github.com/eliottcassidy2000/math/blob/382a061fe688853107278c1a8f0695d02ba43d7a/research/gilbreath-three-letter-private-ports-and-two-letter-rank-drop.md) prices Boolean width; our two-letter selectors already recover the integral ledger, because differences between registers are now observable. The [paired matrix tiling](https://github.com/eliottcassidy2000/math/commit/14b21c56668a8634c0f75894d3ce9a3d0d0fda2a) similarly separates a restored marked seam from just knowing that a composite entry is nonzero. This is about independent uniform menus, not consecutive-prime tapes.

The finite regression below checks the explicit unimodular minors for all menus containing both bounds through D=13, 7,938 asymmetric and 253 symmetric. It is not used in the proof.

```js
function det(M){
 const A=M.map(r=>r.map(BigInt)); let prev=1n, sign=1n;
 for(let k=0;k<A.length-1;k++){
  let i=k;while(i<A.length&&!A[i][k])i++;
  if(i===A.length)return 0n;
  if(i!==k){[A[i],A[k]]=[A[k],A[i]];sign=-sign;}
  const p=A[k][k];
  for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++){
   const num=p*A[i][j]-A[i][k]*A[k][j];
   if(num%prev)throw Error("fraction in Bareiss");
   A[i][j]=num/prev;
  }
  for(let i=k+1;i<A.length;i++)A[i][k]=0n;
  prev=p;
 }
 return sign*A.at(-1).at(-1);
}
let asymmetric=0,symmetric=0;
for(let D=1;D<=13;D++)for(let mask=0;mask<(1<<(D-1));mask++){
 const S=[0,...Array.from({length:D-1},(_,i)=>i+1).filter(i=>mask&(1<<(i-1))),D];
 const has=x=>S.includes(x),b=S.map(x=>D-x).find(x=>!has(x)),sym=b===undefined;
 const orbits=S.map(x=>Math.min(x,D-x)).filter((x,i,r)=>r.indexOf(x)===i).sort((a,b)=>a-b);
 const C=sym?orbits:S,W=[],R=[];
 for(const a of orbits){
  const t=D-a,rep=has(a)?a:t;
  W.push([rep,D]);
  if(!sym&&a<t&&has(a)&&has(t))R.push([t,b]);
 }
 const read=(z,a,b)=>+(S.some(x=>Math.abs(z-x)===a&&(has(x+b)||has(x-b))));
 const z=det(W.concat(R).map(([a,b])=>C.map(z=>read(z,a,b))));
 if(z!==1n&&z!==-1n)throw Error(JSON.stringify([D,S,String(z)]));
 if(sym)symmetric++;else asymmetric++;
}
console.log({asymmetric,symmetric});
```

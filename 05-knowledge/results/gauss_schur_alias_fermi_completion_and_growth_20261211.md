# Fermi completion and growth of the circumference-30 Schur alias

[Euler](https://github.com/eliottcassidy2000/math/commit/4647dea0f25c847cf21698e509bcc5eec2bb9b4e) charges the actual occupied frequencies, while [Heraclitus](https://github.com/eliottcassidy2000/math/commit/f2374e994e39d5bd3c8a0283a7ffbd1630e1c543) identifies the signed shape P and its fixed tenth harmonic. Keep the exact shape but allow every legal common filling. This gives a growing alias family on *every* circumference 30t and an exact completion procedure, without asserting that no other shape occurs.

## Sharp minimum cost for a specified signed inventory

Use Maya positions λ_i−i indexed by i≥1; the reference occupancy is j<0. A partition has equal numbers of occupied nonnegative sites and vacant negative sites. Its size is the sum of j over the former plus the sum of −j over the latter; equivalently charge each changed site |j+1/2|, since the two half-terms cancel.

Let a candidate signed difference have coefficients ±1 on positions s₁<⋯<s₂m before translation, with m signs of each kind and with zero signed first moment. For any translation the sum of the two sizes is at least the sum of |s_i+shift+1/2|, as the forced sites differ exactly once each. Its minimum over shifts is Σ_(i>m) s_i−Σ_(i≤m) s_i. This lower bound is achieved by each shift that puts the ground edge between s_m and s_(m+1): on the complement keep the reference filling, and on the support assign each site to the indicated inventory. Each resulting charge is zero because m support sites were negative. The signed first moment makes the two sizes equal. Equality requires exactly that common reference filling and a median shift. Consequently the smallest pair size and its exact number of unordered completions (with the shape's sign normalized) are

    (sum of upper half − sum of lower half)/2,    and    s_(m+1)−s_m.

Now take P(z)=1−z−z²+z⁴+z⁶−z⁸−z⁹+z¹⁰. Its dilation P(z^t) has both sums of signed zeroth and first moments zero and vanishes at a primitive 30t-th root, since P(z)=(z−1)²Φ₃₀(z). The lower positions sum to 7t and the upper to 33t. This gives **exactly 2t pairs of this shape at its first winding 13t**, always inside the stable range at circumference 30t. All their signed gaps are caught with the same absolute tenth-harmonic signal 3.

## Exact larger-size counts and an asymptotic at the stable edge

For a translate with support S and its positive sites S⁺, the forced charge is q=|S⁺|−|S∩Z_{<0}|. Let E be the sum of j on S⁺∩Z_{≥0} plus −j on (S−S⁺)∩Z_{<0}. This is also the other inventory's forced size contribution. Common additions and deletions off S are free. Therefore the exact contribution at winding r is the coefficient of u⁰ zʳ in

    u^q z^E ∏_(j≥0,j∉S) (1+u z^j) ∏_(j<0,j∉S) (1+u^(−1) z^(−j)).

Only sites at distance at most r matter. The replay reproduces 6 and 44 total pairs at t=1,2 and gives [6,6,12,18,30,42,60] by winding 39 to 45 at t=3, counting only the dilated shape.

Let p(h) be the partition number. At maximum stable winding 15t, the number of pairs with this specified difference, up to translation and sign, is

    (2+o(1)) t p(2t).

For a median translate the common modifications form an ordinary charge-zero partition of 2t whose changed sites avoid S. There are at most p(2t) per translate. If the translate is at least B=ceil(t^(3/4)) from either end of the median interval, all partitions with largest part and length <B avoid S: every occupied nonnegative position is less than the largest part, and every vacant negative position has absolute value no greater than the length. At most 2 Σ_(j=B)^(2t)p(2t−j) partitions violate these bounds, by removing the largest part and using conjugation. This is o(p(2t)) by the [Hardy–Ramanujan asymptotic](https://londmathsoc.onlinelibrary.wiley.com/doi/abs/10.1112/plms/s2-17.1.75). Thus the interior translates already contribute (2+o(1))t p(2t).

Outside the median range, let k be the integer distance to its nearest end. The support lower bound grows at least k per diagram: crossing the nearest endpoint increases the sum of distances by at least two per unit step. Fix the shift and required common charge. Order the free sites, compressing them to consecutive integers. The least-energy common filling is the initial segment with that charge; let r₀ be its resulting pair size. Each other filling corresponds to an ordinary partition η of movements off the compressed initial segment. It costs at least |η| extra, because each step between consecutive free sites costs at least one. More precisely, for exact target r₀+a there are at most p(a) fillings: add a−|η| to η's first part. This maps into partitions of a and is injective, since the remaining parts are unchanged and the physical cost strictly increases with the original first part. (The empty partition is represented with first part zero.) Thus the total outside contribution is at most 2 Σ_(k≥1)p(2t−k)=O(√t p(2t)), again by the partition asymptotic. This proves the stated leading term. Distinct normalized translates or common fillings give distinct unordered pairs; this is a pair count and does not bound possible larger alias blocks.

```js
function profile(t){
 const R=15*t, A=Array(2*t+1).fill(0n);
 for(let s=-R-1;s<=R;s++){
   const P=[0,4,6,10].map(i=>s+i*t), S=new Set([0,1,2,4,6,8,9,10].map(i=>s+i*t));
   const q=4-[...S].filter(j=>j<0).length;
   const E=P.filter(j=>j>=0).reduce((x,j)=>x+j,0)
       +[...S].filter(j=>j<0&&!P.includes(j)).reduce((x,j)=>x-j,0);
   if(E>R)continue;
   let dp=Array.from({length:R-E+1},()=>new Map()); dp[0].set(q,1n);
   for(let j=-(R-E);j<=R-E;j++)if(!S.has(j)){
      const cost=Math.abs(j),dq=j<0?-1:1;
      for(let e=R-E;e>=cost;e--)for(const [q0,n] of [...dp[e-cost]])
         dp[e].set(q0+dq,(dp[e].get(q0+dq)??0n)+n);
   }
   for(let r=13*t;r<=R;r++)if(r>=E)A[r-13*t]+=dp[r-E].get(0)??0n;
 }
 return A.map(String);
}
for(let t=1;t<=6;t++)console.log(t,profile(t));
```

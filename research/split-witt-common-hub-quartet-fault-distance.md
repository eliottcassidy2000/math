# A common hub improves the quadratic noisy quartet bank

Fix n≥4 names, one hub a, and k auxiliary anchors B, with 1≤k≤n−3. Read precisely the quartets containing a and at least one element of B. The remaining set U has m=n−1−k≥2. Size and exact minimum signed quartet distance, for the full rational linear code, are
```
N = binom(n−1,3)−binom(n−1−k,3),          d = k.
```
This gives a quadratic-size bank at any fixed mixed budget 2t+e<k. It improves the size of the [disjoint anchor pairs](https://github.com/eliottcassidy2000/abstract-structures/blob/75d76a46f0895f5a6ae5de843011edd8fb7fd991/abstract-concepts/witt-matching-anchor-quartet-fault-distance.md) whenever both apply and k≥2. The saving is binom(k,2)(n−4)−binom(k,3), by inclusion–exclusion, and the common-hub bank works all the way to k=n−3. This does not claim optimality over all banks (compare [the sharper six-mark census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1c3906bc307ca3a8270e4d46abffac842c74a57d/sources/split-witt-six-mark-optimal-noisy-quartet-banks.md)).

## Proof: one reserved witness per anchor

Subtract vertex gauges to make the hub row zero, as in [Riemann's anchor-star argument](https://github.com/eliottcassidy2000/math/blob/0c86b571a0e5c810f97caba26b907d1c70f920f8/research/riemann-split-witt-anchor-star-quartet-fault-distance.md). Treat each nonhub pair weight as a color. Its quartet symbol is nonzero iff the triangle off the hub has more than one edge color. A nonzero codeword corresponds to a nonconstant coloring. Count mixed triangles touching B.

* If the edges on U are not all one color, every b∈B has a mixed triangle with two names of U. Otherwise all U-edge colors would coincide with the colors on the spokes from b, by connectivity of the complete graph on U. This gives k distinct triangles.
* Suppose all U edges have color c, and at least one B–U edge bu differs from c. There are at least m−1 distinct mixed triangles b,u,v for v∈U−{u}. For every b′∈B−{b}, if any spoke b′v differs from c, take a mixed triangle b′,v,w with two names of U. Otherwise take b,b′,u, whose bu and b′u colors differ. These are all distinct. The total is at least m+k−2≥k.
* If all edges touching U have color c, choose bb′ in B of a different color. There are m mixed triangles bb′u. For each other b″∈B, either bb′b″ is mixed or bb″ has the same non-c color as bb′. In the latter case take bb″u₀ for a fixed u₀∈U. Again these are distinct and give m+k−2≥k.

One changed edge joining two names from U contributes exactly one mixed triangle per b, so equality holds. It can be realized by one isolated depth-one collision over q≥n. The proof also works for equality comparisons over any base field, before imposing valuative realizability.

## Replay

For a direct small check, color each off-hub edge 0 or 1. This is enough to certify a lower bound for arbitrary colors in a finite replay: for any nonconstant coloring merge into the two colors given by one selected color versus all others. No additional mixed triangle can be created. The following traverses 134,260 nonconstant colorings across all k when 4≤n≤7, and obtains d=k in every case.

```js
for(let n=4;n<=7;n++) {
 const m=n-1, edge=(i,j)=>j*(j-1)/2+i, max=(1<<(m*(m-1)/2))-1;
 for(let k=1;k<=n-3;k++) {
  const ts=[];
  for(let i=0;i<k;i++) for(let j=i+1;j<m;j++) for(let l=j+1;l<m;l++)
   ts.push([edge(i,j),edge(i,l),edge(j,l)]);
  let best=Infinity;
  for(let mask=1;mask<max;mask++) {
   let count=0;
   for(const [x,y,z] of ts) {
    const a=(mask>>x)&1,b=(mask>>y)&1,c=(mask>>z)&1;
    if(a!==b || a!==c) count++;
   }
   best=Math.min(best,count);
  }
  if(best!==k) throw Error([n,k,best]);
 }
}
```

This retains the entire local named split tree, not only the exponential charge or a scalar invariant, and supplies no global descent.

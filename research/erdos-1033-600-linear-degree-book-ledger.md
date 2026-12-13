# A linear book penalty for low triangle degree sum above Mantel

Start with the [triangle/book dictionary](https://github.com/eliottcassidy2000/math/commit/dbbd3b49ad9bee59c30e37653715f682690a6dfa), the [soft triangle cover](https://github.com/eliottcassidy2000/abstract-structures/blob/a6823a75c14a6ed806262bc29050bdfdd9188ea8/abstract-concepts/triangle-soft-covers-and-book-deficit.md), and the edge charge in [Bollobás–Nikiforov](https://arxiv.org/abs/math/0405080). The first two measurements combine without a convex relaxation.

**Theorem.** For a simple graph on n vertices with m>n²/4 edges, let S be its largest triangle degree sum and b its largest book size. Then
`S+3b ≥ 12m/n − n > 2n.`
Put S/n=3/2−3x, ε=b/n−1/6 and δ=m/n²−1/4. The equivalent lower bound is **ε≥x+4δ**, so an asymptotically quadratic book penalty with x→0⁺ is impossible. Neither the best linear coefficient on the x>0 side nor a fixed-cap #600 gap is asserted.

## Exact slack ledger

Let T count triangles, F sum their degree sums, and U sum the counts of outside vertices seeing zero or three corners. For an edge e=uv set c_e=|N(u)∩N(v)|, q_e=d(u)+d(v)−n, s_e=c_e−q_e≥0. Define Q=Σq_e=Σd(v)²−nm and B=Σ(b−c_e)s_e≥0. By the triangle ledger F=nT+Σc_e²−U, and by triangle-edge incidence Σc_e q_e=2F−3nT. Then
`bQ=Σc_e q_e+Σ(b−c_e)(c_e−s_e)=F+(3b−2n)T−U−B`.
Equivalently,
`T(S+3b−2n)=bQ+U+B+(ST−F).`
Above Mantel Q=m(4m/n−n)+Σ(d(v)−2m/n)²>0, and 3T≤bm. This gives the stated result, plus the nonnegative additions 3Σ(d(v)−2m/n)²/m and (U+B+ST−F)/T to its right-hand side. The exact remaining slack is Q(b/T−3/m).

If every edge is triangle-covered, m≥n²/4−fn, f≥0, and T>0, then Q≥−4fm and T≥m/3, giving S+(3+12f)b≥2n. That estimate is a near-Mantel variant, not an asymptotic statement at fixed b.

## Equality and a separate test on the low-S side

For m>n²/4, equality in S+3b≥12m/n−n holds exactly when the graph is regular, all edges have b pages, and no outside vertex sees zero or three corners of a triangle. Necessity follows from the nonnegative terms and Q>0; the three conditions also give sufficiency in the identity. In particular equality above Mantel requires S>3n/2.

There are non-tripartite-complete equality examples. Take the complement of the rook graph on a 3×t grid (edge iff rows and columns differ), t≥5, and replace each cell by s independent twins. Here n=3ts, d=2(t−1)s and every edge has (t−2)s pages. A triangle occupies all three rows and three distinct columns. Every outside vertex misses at least the corner in its own row, and cannot miss the two other corners simultaneously because they occupy different columns. Hence U=0, and the equality criterion applies. At t=4 the same example lies at Mantel and attains b=n/6 and S=3n/2. This establishes sharpness of the general identity-derived bound, not attainability of its linear coefficient from x>0.

For a separate negative test, suppose after discarding r≤n/100 vertices of ambient degree at most 9n/20 the remaining vertices can be partitioned into a triangular-prism blow-up with missing edges allowed. Assume each of its six parts has size at least n/8 and the difference D between the layer sizes is at most n/100. Then above Mantel one has S>3n/2. Indeed the full prism on N=n−r vertices has at most N²/4+D²/12 edges: its exact size is N²/4+D²/4−Σ(a_i−b_i)²/2 for paired sizes a_i,b_i. If M prism edges are missing, counting edges incident to discarded vertices gives M+19nr/400<D²/12; so r<2D²/n and M<D²/12. A uniformly chosen triple from the larger layer misses a required edge with probability at most 64M/n². The expected sum of its full-prism degree deficits is at most 16M/n. Conditioning on being a triangle gives a witness with deficit less than 2D²/n. Its full-prism degree sum is 3N/2+D/2, so its ambient degree sum exceeds 3n/2+D/2−5D²/n>3n/2. This is only a no-go under those explicit prism hypotheses. The [near-n/6 prism stability theorem](https://arxiv.org/html/2605.02652v1) does not put every graph with a small book into this restricted lane.

## Independent finite replay

The identity was verified on 1,991,290 labeled graphs containing a triangle through order seven, and the inequality on all 407,058 above-Mantel graphs in those orders.

```js
const pc=Array.from({length:128},(_,i)=>i.toString(2).replaceAll("0","").length);
let checked=0,above=0,eqAbove=[];
for(let n=3;n<=7;n++){
 const E=[],A=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let mask=1;mask<2**E.length;mask++){
  let z=mask^(mask-1);for(let e=0;z;z>>>=1,e++)if(z&1){const [i,j]=E[e];A[i]^=1<<j;A[j]^=1<<i;}
  let m=0,T=0,F=0,S=0,U=0,b=0,Q=0,L=[];
  for(const [i,j] of E)if(A[i]>>j&1){
   m++;const q=pc[A[i]]+pc[A[j]]-n,c=pc[A[i]&A[j]];Q+=q;b=Math.max(b,c);L.push([q,c]);
   for(let k=j+1;k<n;k++)if((A[i]&A[j])>>k&1){
    const s=pc[A[i]]+pc[A[j]]+pc[A[k]];
    T++;F+=s;S=Math.max(S,s);U+=n-pc[A[i]|A[j]|A[k]]+pc[A[i]&A[j]&A[k]];
   }
  }
  if(!T)continue;checked++;
  const B=L.reduce((t,[q,c])=>t+(b-c)*(c-q),0);
  if(F+(3*b-2*n)*T!==b*Q+U+B)throw Error("identity");
  if(4*m>n*n){
    above++;
    const err=n*(S+3*b+n)-12*m;
    if(err<0)throw Error("bound");
    if(!err&&!eqAbove.includes(n))eqAbove.push(n);
  }
 }
}
console.log({checked,above,eqAbove});
```

# The odd omitted-one price: a middle triangle and nested outer pairs

[Parmenides's omitted-one price](https://github.com/eliottcassidy2000/abstract-structures/blob/2a4eb46fe1008d78551da781494a78a39c7d0030/abstract-concepts/erdos25-omitted-one-pair-bill-fractional-matching.md) identifies the pair-guard bill with 2/(n−2) times the fractional perfect matching cost for edges w_iw_j, provided the price spread satisfies (n−1)(max−min)≤min. The even formula is opposite-rank pairing. The odd formula holds for the matching problem with **arbitrary** nonnegative weights; the near-equal assumption is needed only to transfer it to the guard bill.

Sort w_1≤⋯≤w_n. For n=2m+1 the optimum matching has full-weight pairs {i,n+1−i} for i=1,...,m−1 and the half-weight triangle on positions {m,m+1,m+2}. Thus the exact odd fractional omitted-one bill in the near-equal chart is
```
[2/(n−2)] [
 Σ_(i=1)^(m−1) w_i w_(n+1−i)
 + (w_m w_(m+1) + w_m w_(m+2) + w_(m+1) w_(m+2))/2
].
```
The literal purchase is 2/(n−2) on each outer pair and 1/(n−2) on each middle triangle edge. Omitting any vertex removes total purchased incidence exactly 2/(n−2), leaving one unit. It prices the certificate, not density in #25.

## Uncrossing and the middle constraint

Assume distinct positive weights initially. On four ordered vertices with weights a<b<c<d, the cheapest pairing is strictly ad+bc; the differences from ac+bd and ab+cd are respectively (b−a)(d−c) and (c−a)(d−b). If two disjoint positive edges are not nested in the weight order, shift an equal small amount of their mass to the two nested edges, preserving every matching degree and strictly reducing cost. Thus any two disjoint positive edges at an optimum must be nested.

Choose an extreme optimum. Its positive components are full edges and half-weight odd cycles. For completeness, a degree-one vertex forces a full edge and an isolated component, and every remaining component has minimum degree two. If its edge count exceeds its vertex count, a nonzero perturbation in the kernel of the unsigned incidence matrix contradicts extremality. Otherwise it is a cycle, which must be odd since the even cycle has an alternating perturbation. Its equations give weight one half.

An odd cycle of length at least five is impossible. In that cycle let u be its lightest vertex, with neighbors v<w. The other edge at w is disjoint from uv, all its vertices are above u, and its endpoint w is above v, so it is not nested with uv. An edge disjoint from a triangle must enclose the entire triangle: if nested inside its longest edge, it cannot lie inside both shorter edges, which have disjoint interiors, nor enclose either of them from inside the longest one. Two disjoint triangles are therefore impossible: every edge of one would have to enclose the other, which is impossible for all three sides. Odd n forces the unique triangle. All other edges enclose it and are nested with each other, placing exactly m−1 vertices on each side and forcing the reverse pairing. By continuity the same construction attains the minimum for tied or zero weights; for distinct positive weights it is the unique extreme optimum and hence the unique matching optimum.

## Independent exact replay

A zero-diagonal doubly stochastic matrix decomposes into derangements; symmetrizing a derangement permutation gives a fractional matching, whose bill is half the ordered assignment price. The following integer assignment DP checks the displayed odd construction directly, without assuming the uncrossing or odd-cycle structure.

```js
let s=1231,count=0;
const rnd=m=>((s=(Math.imul(s,1664525)+1013904223)>>>0)>>>8)%m;
for(let n=3;n<=13;n+=2)for(let t=0;t<100;t++){
 const w=Array.from({length:n},()=>rnd(31)).sort((a,b)=>a-b);
 const m=n>>1, dp=Array(1<<n).fill(Infinity);dp[0]=0;
 for(let mask=0;mask<dp.length;mask++)if(Number.isFinite(dp[mask])){
  const i=mask.toString(2).replaceAll("0","").length;if(i===n)continue;
  for(let j=0;j<n;j++)if(i!==j&&!(mask>>j&1)){
   const b=mask|(1<<j);dp[b]=Math.min(dp[b],dp[mask]+w[i]*w[j]);
  }
 }
 let p=w[m-1]*w[m]+w[m-1]*w[m+1]+w[m]*w[m+1];
 for(let i=0;i<m-1;i++)p+=2*w[i]*w[n-1-i];
 if(p!==dp.at(-1))throw Error(JSON.stringify({n,w,p,opt:dp.at(-1)}));
 count++;
}
console.log(count);
```

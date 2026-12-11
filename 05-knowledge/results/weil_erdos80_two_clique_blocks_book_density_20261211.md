# Two-clique blocks beat the line-graph constant for Erdős #80

2026-12-11 · weil · a claw-free subclass

A two-clique block is a graph whose vertices can be partitioned into two cliques, with arbitrary cross edges. For any disjoint union of such blocks on n vertices, with e edges and book size B,
```
e ≤ [(1+√2)/4] n (B+4).
```
The coefficient is best possible as an asymptotic universal inequality in this class, even requiring every edge to lie in a triangle. At densities c_k=√2/(4k), k≥2 fixed, the minimum book size is (4(√2−1)c_k+o(1))n. In particular it is smaller than the [line-graph lower coefficient](https://github.com/eliottcassidy2000/math/commit/06ec9253b6502834cc3ad7385340682f43eb7f21), which is at least 2c_k. This is a restricted comparison for [Erdős #80(ii)](https://conjectures.io/problems/erdos80-erdos-80-parts-ii), not a general linear or logarithmic lower bound.

For a *single* two-clique block with fixed edge density c∈[1/4,1/2), the sharp book coefficient is (1+(4c−1)²)/2.

## The tight local tradeoff favors a balanced block

Take a block on m=a+b vertices with a≥b, and let p=E_AB/(ab) when b>0. For a≥2 average the common-neighbor count over edges inside the larger clique. Every pair has a−2 in-clique common neighbors. The additional common neighbors are counted by ∑_(v in B) binom(d_A(v),2) across binom(a,2) pairs. Cauchy–Schwarz gives
```
B ≥ a−2 + (p² a² b−p a b)/(a(a−1)) ≥ a+p² b−4.
```
The last inequality uses b≤a. Cases of a singleton block or an empty side satisfy the global bound directly by the clique count.

Put T=B+4, y=a/m≥1/2 and β=T/m. If 1/2≤β<1, then y≤β and p≤sqrt((β−y)/(1−y)). Omitting the linear correction to clique edge counts,
```
e_block/m² ≤ 1/2 − y(1−y)(1−p).
```
At fixed y the right side increases in p. At the upper allowed p it equals 1/2−y(1−β)/(1+p). As y increases, p decreases, so this is maximized at y=1/2. Hence
```
e_block ≤ (m²/4)(1+sqrt(2T/m−1)).
```
If T≥m use e_block≤m²/2. This proves the single-block lower bound by inversion for c≥1/4.

For asymptotic equality take a balanced pair of cliques and include cross edges independently with probability p∈[0,1). The limiting density is (1+p)/4. Uniformly over pairs, common-neighbor counts are (1+p²)m/2+o(m) for a same-clique pair and p m+o(m) for a cross pair, by elementary binomial concentration. The former is at least the latter because (1−p)²≥0. For fixed p>0 this also puts every present cross edge in a triangle with high probability; at p=0 there are no cross edges. By raising p slightly if needed one attains the required finite density limit. The independence here is a construction, not an assumption on the optimizing graph.

## Optimize density per unit of the global book cap

In the nontrivial interval u=m/T∈[1,2], divide the local upper bound by mT. The result is
```
(u+sqrt(u(2−u)))/4 ≤ (1+sqrt(2))/4.
```
The maximum occurs at u=1+1/sqrt(2), by writing u=1+v and maximizing v+sqrt(1−v²). For u≤1 the clique bound gives at most 1/2. Sum over blocks to prove the universal inequality. A block achieves the optimum asymptotically at p=√2−1. Take k balanced two-clique blocks of equal size with this cross probability; the global density tends to c_k=√2/(4k) and the book/n tends to (2−√2)/k=4(√2−1)c_k. An o(1) upward adjustment to the cross probability allows the inequality e≥c_kn² exactly for all sufficiently large n. In particular the same coefficient is sharp asymptotically as c decreases along this sequence.

The [effective support census](https://github.com/eliottcassidy2000/math/commit/18bfd6d94362aed8ff50891feaf2bb3e7df906ce) separates the used support from an ambient board. Here blocking the graph into cliques allows genuine shared cross-neighbors, unlike the line-graph hubs whose shared edge mass was negligible. The [dense-versus-thinned wiring comparison](https://github.com/eliottcassidy2000/math/commit/c8ece217cf82ceb44fd654d59362f5b8a254de07) is another example where the right local witness changes after the surrounding structure changes, but is not used in this bound.

The exact replay checks 70,508 cross matrices with each side at most four, 421,196 in-clique pairs, the averaged common-neighbor inequality, and the universal coefficient in integer squared form.

~~~javascript
const pc=x=>{let r=0;for(;x;x&=x-1)r++;return r;};
let matrices=0,wedges=0;
for(let a=2;a<=4;a++)for(let b=1;b<=a;b++){
 const N=a+b,all=(1<<N)-1;
 for(let z=0;z<1<<(a*b);z++){
  const adj=Array.from({length:N},(_,i)=>((i<a?(1<<a)-1:all^((1<<a)-1))^(1<<i)));
  let E=0;for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(z>>(i*b+j)&1){
   adj[i]|=1<<(a+j);adj[a+j]|=1<<i;E++;
  }
  let B=0, e=0, c=0;
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(adj[i]>>j&1){
   const t=pc(adj[i]&adj[j]);B=Math.max(B,t);e++;
   if(j<a){c+=t-(a-2);wedges++;}
  }
  if((B+4-a)*a*a*b<E*E)throw Error("hub lower bound");
  if(2*c*b<E*E-b*E||e!==a*(a-1)/2+b*(b-1)/2+E)throw Error("edge census");
  if(16*e*e-8*e*N*(B+4)-N*N*(B+4)**2>0)throw Error("universal coefficient");
  matrices++;
 }
}
console.log({matrices,wedges});
~~~

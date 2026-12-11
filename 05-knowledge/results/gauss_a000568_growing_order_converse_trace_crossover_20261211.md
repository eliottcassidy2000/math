# A growing-order crossover for the tournament converse trace

Continue [Riemann's fixed-order trace expansion](https://github.com/eliottcassidy2000/math/commit/22f87dee0b898a3b6db5899a16b1b1a7a49d8abd). Let n grow, write M=binom(n,2), and let Δ_n(L) be the trace of the L-step **physical** arc-flip count on the unlabelled tournament quotient minus its converse-twisted trace. Put

    z=exp(−2L/M),   s_n=(n/2)z−log n+1.

The asymptotic boundary is z=2(log n−1)/n. Two precise statements hold:

1. For every fixed ε>0, uniformly at s_n≤−ε and at either length parity,

    Δ_n(L) = 2(M−6)^L + 12(M−10)^L + O_ε((M−6)^L z^4).

2. Along even L and s_n→s finite,

    (1/n) log(Δ_n(L)/M^L) → max(s,0).

In particular just above this threshold, large Fourier supports dominate the bounded-degree spectrum on the even subsequence. This is a joint n,L limit and does not replace the fixed-size asymptotics. On odd lengths the upper bound still holds, but the lower bound may face signed cancellation and is not asserted here.

## Upper bound by an unsigned support envelope

The signed Fourier support count t_k satisfies t_k≤g_k and t_k≤g_(M−k), where g_j counts ordinary unlabelled simple n-vertex graphs with j edges. The second inequality just complements the support and forgets its signs. The converse gap is twice Σ_(k odd) t_k(M−2k)^L. Its first two positive-side degrees are 3 and 5, with multiplicities 1 and 6.

Use the unsigned orbit polynomial G_n(u)=Σ_j g_j u^j. In Burnside's formula a permutation with f fixed vertices has at most binom(f,2)+n/2 singleton edge orbits, and at most M/2 edge orbits of length at least two. For u=O(log n/n), each such remaining orbit contributes at most 1+u². The number of permutations with f fixed points is at most n!/f!. Therefore

    G_n(u) ≤ exp(O(log² n)) · Σ_(f=0)^n exp(u f(f−1)/2)/f!.

Write u=(2/n)(log n−1+b). For b fixed and f≥1 the summand is at most exp(f·h(f)), where h(f)=1+uf/2−log f. The function h is convex. Choose a sufficiently large fixed f_0, with h(f_0)<0 for all large n. Since h(n)=b, all f≥f_0 have h(f)≤max(b,0). Thus log G_n(u)≤n max(b,0)+O(log² n). For a bounded varying b the same bound is uniform. By comparing positive or negative normalized eigenvalues with exp(−2 min(k,M−k)/M), this gives the upper logarithmic bound for Δ; it holds with absolute values at either parity.

To get the sharper two-mode expansion, set u_*=(2/n)(log n−1−ε), u'=(2/n)(log n−1−ε/2). For K=ceil(log^4 n), the coefficient tail Σ_(j≥K)g_j u_*^j is at most (u_*/u')^K G_n(u'), and is smaller than every negative power of n. For j<K, the graph can be encoded on 2j vertices after dropping isolates, so g_j≤(Cj)^j for an absolute C. Consequently Σ_(j≥7)g_j u_*^j=O_ε(u_*^7): the j=7 term has constant size after normalization, and the sum of terms j≥8 below K, after dividing by u_*^7, is at most (CK)^7 Σ_(i≥1)(CKu_*)^i=o(1). The same estimate holds at every u≤u_* by nonnegativity.

On the positive side, for k≥7, (M−2k)/(M−6)≤exp(−2(k−3)/M). On the negative side replace k by j=M−k and use the same bound for the absolute value. Here j≥floor(n/2) by the matching floor, so it too exceeds 7 at large n. Dividing the omitted eigenvalues by (M−6)^L and summing at z yields O(z^4), proving the first assertion.

## Lower bound on even lengths

Suppose s_n→s>0. Tilt the labelled graph count by edge odds z, taking independent edges with probability p=z/(1+z). Then p=(2/n)(log n−1+s+o(1)). With probability 1−o(1) the graph is asymmetric. A short proof in this particular regime: if an edge orbit of length h≥2 is fixed by a permutation, the probability contribution is (1−p)^h+p^h≤exp(−p(1−p)h), by comparison with its length-two norm. If a permutation moves v≤n/2 vertices the number of moved edges is at least v(n−(v+2)/2). The automorphism union bound using n^v permutations is then o(1). If the permutation fixes f≤n/2 vertices, at least M−binom(f,2)−n/2 edges move. Use the bound n!/f! on the number of permutations. The common logarithmic contribution log(n!)−p(1−p)M+O(np) is −sn+o(n). The remaining terms are −log(f!)+p(1−p)binom(f,2), uniformly O(1) from above for f≤n/2: use the same convexity bound on f≥f_0, now with h(n/2)<0. Their sum still tends to zero, proving asymmetry.

Edge-count parity is asymptotically fair since (1−2p)^M→0, and the number k of edges is O(n log n) with probability 1−o(1). Therefore a positive fraction of the tilted labelled graph mass has odd k, trivial automorphism, and k=O(n log n). Such supports all contribute to the signed Fourier orbit count, with exactly n! labelled graphs per orbit. On these k,

    (1−2k/M)^L ≥ z^k exp(−O(log³ n)),

since the quadratic error L k²/M² is O(log³ n). At even L every other term is nonnegative, giving Δ_n(L)/M^L at least a constant times exp(−O(log³ n))(1+z)^M/n!. Its logarithm divided by n tends to s. If s≤0, the degree-three term alone gives logarithmic lower limit zero. This proves the kink.

## Finite exact replay

This uses the signed partition formula to evaluate the actual integer walk traces on both sides of the proposed scale at orders 12 through 32. The finite values are illustrative; the asymptotic boundary is proved above, not extrapolated from them.

```js
'use strict';
const ok=(p,s)=>{if(!p)throw Error(s);};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const fact=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v;};
function* partitions(n,m=1,acc=[]){if(!n){yield acc;return;}for(let i=m;i<=n;i++)yield* partitions(n-i,i,[...acc,i]);}
function spectrum(n){
 const N=n*(n-1)/2,den=fact(n),t=Array(N+1).fill(0n);
 for(const p of partitions(n)){
  let z=1n;const mult=new Map();
  for(const x of p){z*=BigInt(x);mult.set(x,(mult.get(x)||0)+1);}
  for(const x of mult.values())z*=fact(x);
  const f=Array(N+1).fill(0n);f[0]=den/z;let deg=0;
  const add=(l,sign)=>{for(let k=deg;k>=0;k--)f[k+l]+=sign*f[k];deg+=l;};
  for(let i=0;i<p.length;i++){
   const a=p[i];for(let k=0;k<Math.floor((a-1)/2);k++)add(a,1n);
   if(a%2===0)add(a/2,-1n);
   for(let j=0;j<i;j++){const b=p[j],c=gcd(a,b);for(let k=0;k<c;k++)add(a*b/c,1n);}
  }
  for(let i=0;i<=N;i++)t[i]+=f[i];
 }
 return t.map(x=>{ok(x%den===0n&&x>=0n,'integral nonnegative coefficient');return x/den;});
}


function replay(){
 const out=[];for(let n of [12,16,20,24,28,32]){
  const spec=spectrum(n),M=spec.length-1;
  for(const eps of [-.5,.5]){
   let z=2*(Math.log(n)-1+eps)/n;
   const L=2*Math.round(-M*Math.log(z)/4);
   let b=0n;
   for(let k=3;k<=M;k+=2)b+=2n*spec[k]*BigInt(M-2*k)**BigInt(L);
   const peak=2n*BigInt(M-6)**BigInt(L),pair=12n*BigInt(M-10)**BigInt(L);
   const base=BigInt(M)**BigInt(L);
   if(b<peak+pair)throw Error("even positivity");
   out.push([n,eps,L,Number(1000000n*b/(peak+pair))/1e6,Number(1000000n*b/base)/1e6]);
  }
 }
 return out;
}
console.log(replay());
```

# The limiting optimal retention curve for balanced palindrome scores

For balanced length-2m half-words beginning in 1, require score separation at least x·4^m, and maximize the fraction retained. For each fixed x>0 this fraction tends to a continuous, convex, nonincreasing function R(x). The [individual adjacent-gap law](https://github.com/eliottcassidy2000/math/blob/2ac6ab099e7cd43b8d25805d81ce10b17eaafab7/research/weil-chord-palindrome-adjacent-gap-limit-and-dyadic-heavy-tail.md) does not imply this optimum: consecutive gaps in the same block share a random scale and the spacing constraint includes nonadjacent conflicts.

## Block formula and error

Take k suffix bits and group the codebook by the remaining prefix. For each suffix weight w=0,…,k, order its k-bit strings. Give them increasing scores with first score zero and each consecutive gap of carry type (a,b) equal to
```
W(a,b) = K(a,b)/2^(a+b+2),
K(a,b) = 6+2^(a+2)(4^b−1)+2^(b+3)(4^(a−1)−1).
```
This is the coefficient from the [marked carry formula](https://github.com/eliottcassidy2000/math/blob/0957ebf16a6f92d330282a0883c37604a2a08eaa/research/chord-palindrome-pruning-binomial-rank-screen.md). Let A_(k,w)(u) be the largest cardinality with spacing at least u in the resulting finite score list. Greedily choosing the earliest available score is exact. Then
```
B_k(x)=(1/2^k) Σ_(w=0)^k ∫_0^1 A_(k,w)(x/y) dy,
B_k(x)−(k+1)/2^k ≤ R(x) ≤ B_k(x).
```
Use value one at y=0. In particular the error from joining blocks is uniform in x.

**Proof.** For fixed k,w the number of prefixes per global address tends to 2^−k, by the ratio of binomial coefficients binom(2m−k−1,m−w−1)/binom(2m−1,m−1). A uniform such prefix has its first any fixed number of free bits asymptotically independent and fair, by the same finite falling-factorial ratio. The binary fraction encoded by its stripped prefix therefore converges in law to uniform y∈[0,1] (first approximate by a fixed number of bits). For fixed k the exact Kz+C+2d formula makes every internal gap divided by 4^m equal to yW(a,b) up to a uniform o(1) error, using the binary prefix fraction for y. A finite spacing decision has only finitely many limiting discontinuities in y, which have zero limiting measure. Thus the normalized sum of optimal within-block cardinalities tends to B_k(x).

That sum bounds global retention from above. To glue independent block optima, drop at most the first retained score of a block if it conflicts with the previous retained score: its second is one full spacing farther into the block, so cannot conflict with any earlier block. This loses at most one per prefix, with normalized loss tending to (k+1)2^−k. Hence the limsup and liminf agree as k grows, and the bounds follow. If D_j is the maximum j-point spacing of a single suffix block, its integrated cardinality is 1+Σ_(j≥2)(1−x/D_j)_+. Each term is continuous, convex and nonincreasing. The uniform bracket transfers all these properties to R. Monotonicity and continuity also give convergence of the finite-m fraction uniformly on each compact interval of positive x: choose a finite mesh on which the continuous limit changes little, use pointwise convergence at mesh points, and squeeze between them.

## Integer replay for three numerical brackets

For k=14 and 2,048 equally spaced integration intervals the certified (lower, upper) numerators on denominator 33,554,432 are:
```
x=1: 20,670,354  20,713,347
x=2: 16,214,286  16,257,279
x=4: 11,697,938  11,736,835
```
These bound the limiting fraction, not a finite-m value. Right-endpoint integration is an upper bound since the block cardinality increases with y; use left endpoints for the lower bound and subtract the one-per-prefix cost. The following uses exact integer comparisons (the small integer score computations fit in IEEE exact integer range).
```js
const k=14,M=2048,S=2**k;
function* words(h,w,s=""){if(!h){if(!w)yield s;return;}if(h>w)yield*words(h-1,w,s+"0");if(w)yield*words(h-1,w-1,s+"1");}
const blocks=[];
for(let w=0;w<=k;w++){
 let z=null,P=[0];
 for(const x of words(k,w)){
  if(z!==null){
   const i=[...z].findIndex((v,j)=>v!==x[j]), tail=z.slice(i+1);
   const a=[...tail].filter(v=>v==="1").length,b=tail.length-a;
   const K=6+2**(a+2)*(4**b-1)+2**(b+3)*(4**(a-1)-1);
   P.push(P.at(-1)+(S/2**(a+b+2))*K);
  }z=x;
 }
 blocks.push(P);
}
for(const [x,lo,hi] of [[1,20670354,20713347],[2,16214286,16257279],[4,11697938,11736835]]){
 const count=i=>blocks.reduce((s,P)=>{let v=P[0],n=1;for(const y of P)if(i*(y-v)>=x*M*S){n++;v=y;}return s+n;},0);
 let lower=-(k+1)*M,upper=0;
 for(let i=0;i<M;i++){lower+=count(i);upper+=count(i+1);}
 if(lower!==lo||upper!==hi)throw [x,lower,upper];
}
```
This is the typical-scale rounding/pruning cost of the palindromic chord code. It does not establish any new general Chan–Pak attainment.

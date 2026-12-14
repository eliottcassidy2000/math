# Exact statistical resolution of the fair-parity Gilbreath clock

**PROVED, iid cap-two surrogate only.** The [zero-run forecast](https://github.com/eliottcassidy2000/math/commit/b41e23e5f524e286ca9b9f4b5fcbec93c56c6ec8) and the [cyclotomic rank card](https://github.com/eliottcassidy2000/abstract-structures/commit/28cbf937a93880d4e86cf165e3ef1a29ba878775) give exact memory lower bounds. Rank is not statistical resolution. With fair raw parity and biased divided even bits of probability q, let P(n,k) be the law of k forecasts after n initial zeros. For distinct n,n', put d=2^v₂(n'-n). The forecasts coincide through length d, and their **exact** total variation at the first unequal length is
```text
d_{TV}(P(n,d+1),P(n',d+1))=2^{-(d+1)}q|1-2q|.
```
Hence for k=L+1 with L a power of two, the minimum over distinct phases modulo 2L is exactly 2^-k q|1−2q|, realized precisely by opposite phases if 0<q<1 and q≠1/2. The result holds for irrational bias too. At these opposite phases relative entropy is also exact: 2^-k q(2q−1)log(q/(1−q)).

## Complete pairwise law reduction

Let R_j=F₂[z]/(z^j) and B_j be the product Ber(q) law on its j coefficients. Let M_δ multiply by (1+z)^δ in R_j; negative δ makes sense. Define D_j(δ)=TV(B_j,(M_δ)_*B_j). Then
```text
d_{TV}(P(n,k),P(n',k))=2^{-k}D_k(n'-n)+sum_{0<=j<k}2^{-(j+1)}D_j(n'-n).
```
The same mixture identity holds for relative entropy and squared Hellinger distance (using the same base/normalization on each side).

Indeed after n zeros the unused raw tail is still iid. Its first odd position J is exactly the first forecast 1: before J, the zero/two values are the scaled binary Pascal transform of the divided even inputs; at J the unique entering odd bit gives 1; after J the maximum-height ancestry test excludes 2 and unitriangular injection of fresh fair parity gives iid fair output, independent of the prefix conditional on J. Thus J<k and J≥k are observable, disjoint strata whose respective weights are 2^−(J+1) and 2^−k, independent of n.

On a length j even prefix, the transform is T_n: x(z) ↦ (1+z)^(-n-1)x(z/(1+z)). The power series identity is the generating series of coefficients binom(n+s,s−i). The substitution S=z/(1+z) is its own inverse in characteristic two, and 1+S=(1+z)^−1. It follows that T_n itself is an involution and T_n^−1 T_n'=M_(n'−n). Comparing the pushforwards by the inverse first transform proves the reduction.

For δ of lowest set bit d, (1+z)^δ=1+z^d mod z^(2d) since δ/d is odd. For j≤d the relative transform is the identity. At j=d+1 it only toggles the last bit when x₀=1. Under B_j this condition has weight q and then the two last-bit laws are Ber(q) and Ber(1−q), proving both displayed one-letter divergence values. For distinct phases modulo 2L with d<L, marginalization to the earlier length d+1 gives a strictly greater lower bound. Higher bits of n make no difference in a length L+1 forecast since (1+z)^(2L)=1 in its ring.

More generally for d<j≤2d write u=j−d. The first d bits are unchanged, and among the u high bits exactly the ones selected by their u low partners are toggled. If M has law Bin(u,q), D_j is E[TV(Ber(q)^M,Ber(1−q)^M)], an explicit finite binomial sum. For opposite phases at k=d+1, the Hellinger affinity is 1−2^-k q(1−2√(q(1−q))). Independent repetitions multiply affinities. For fixed q≠1/2, estimating this highest bit with fixed nontrivial accuracy therefore needs order 2^k independent **conditioned** forecasts: the converse follows from product TV ≤ sample count times one-sample TV; the upper bound follows from the affinity bound on binary testing error. Waiting for the initial zero histories on an unconditioned tape is not included.

For the full infinite forecast, replace the finite mixture by the sum over j≥0 with weights 2^−(j+1). There is no remaining J=∞ atom. This gives the exact infinite-distance series, bounded by the tail 2^−(d+1).

## Archive and scope

[Clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) separates period from an integral observable; here the additional observable is statistical separation. The [Ducci dual clock](https://github.com/eliottcassidy2000/math/commit/b736aa69c1729b9c7d7df1a008a02c9080ad8ffc) supplies the multiplier 1+z, now acting on a product law rather than counting its fixed space. The contemporaneous [noise-cost result](https://github.com/eliottcassidy2000/abstract-structures/blob/07262100c90bdc5762406d4df3cb3219e43cb439/abstract-concepts/gilbreath-hidden-dyadic-clock-exact-rank-and-noise.md) independently obtains the first unequal block and the order of sample complexity. The additional result here is the exact divergence reduction at every horizon and every pair of phases, including a finite binomial law for the next range. Rule 30's [support/weight split](https://github.com/eliottcassidy2000/math/commit/e4dd79fd0c0ab33212a357305e0906c6648b541f) is a different recurrence and does not inherit the TV formula. For actual prime cones the deterministic marked gate survives; neither the product weights nor the 2^k sample statement transfers.

## Exact replay

Run the fenced JavaScript with Node. Literal integer triangles and weighted binary shears agree in 2,160 phase-pair/width/weight comparisons (including the fair divided-bit exception).

```js
let cases=0; const pc=x=>{let a=0;for(;x;x&=x-1)a++;return a};
for(const [a,b] of [[3,1],[1,3],[2,2]])for(let k=1;k<=6;k++){
 const counts=[];
 for(let n=0;n<16;n++){const c=new Map();for(let s=0;s<3**k;s++){let i=s,w=1,x=Array(n).fill(0);for(let j=0;j<k;j++){const v=i%3;i=(i-v)/3;x.push(v);w*=[a,4,b][v];}let y="";for(let d=0;d<n+k;d++){if(d>=n)y+=x[0];x=x.slice(1).map((z,j)=>Math.abs(z-x[j]));}c.set(y,(c.get(y)||0)+w);}counts.push(c);}
 const weight=(s,j)=>a**(j-pc(s))*b**pc(s);
 for(let n=0;n<16;n++)for(let h=n+1;h<16;h++){
 const observed=[...new Set([...counts[n].keys(),...counts[h].keys()])].reduce((s,x)=>s+Math.abs((counts[n].get(x)||0)-(counts[h].get(x)||0)),0);
 let total=0;for(let j=0;j<=k;j++){let alg=0;for(let x=0;x<2**j;x++){let y=0;for(let i=0;i<j;i++)if((i&(h-n))===i)y^=(x<<i)&((1<<j)-1);alg+=Math.abs(weight(x,j)-weight(y,j));}total+=alg*(j===k?1:4*8**(k-j-1));}if(total!==observed)throw [a,k,n,h,total,observed];
 const d=(h-n)&(n-h);if(k===d+1&&observed!==2*b*Math.abs(a-b)*4**(k-2))throw [observed,a,b,k];cases++;
 }
}
console.log(cases);
```

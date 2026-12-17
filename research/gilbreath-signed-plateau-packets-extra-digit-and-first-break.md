# Signed plateau packets retain extra digits across a compact-lift seam

The [binary compact-lift result](https://github.com/eliottcassidy2000/math/blob/a861ee8ff1229025b9b3b0974c8d0acf3f969051/research/gilbreath-arbitrary-depth-compact-repair-plotkin-law.md) decides whether a finite two-level output has an XOR ancestor. For the **signed linear lift**, take the difference multiplier `Y=X−1` over `Z/p^s`. A finite (possibly Laurent) output has a finite-support ancestor at depth d exactly when it is divisible by `Y^d`. A shift in X is a unit in the local coordinate Y. All assertions here concern this signed collar model, not the nonlinear absolute differences modulo p^s or the prime-2 wall.

## One plateau

The constant-one block of length ℓ is `(X^ℓ−1)/Y`. At depth d≥1 it lifts modulo `p^s` exactly when
```
v_p(ℓ) ≥ s + floor(log_p d).
```
In Taylor coordinates the tested coefficients are `binom(ℓ,j)`, 1≤j≤d. The identity `j binom(ℓ,j)=ℓ binom(ℓ−1,j−1)` gives sufficiency. For necessity take `t=min(v_p(ℓ),floor(log_p d))` and j=p^t. The coefficient of degree j−1 in `(1+Y)^(ℓ−1)` is nonzero mod p: the lowest `v_p(ℓ)` digits of ℓ−1 are p−1, and the characteristic-p binomial factorization makes that coefficient `(-1)^(j−1)`. Thus the tested coefficient has valuation exactly v_p(ℓ)−t.

## Many endpoints in the same marked phase

Let N=p^a with a≥1, r=p^k, and let ℓ_1,…,ℓ_r all have valuation a. Consider the signed output
```
F(X) = product_i (X^(ℓ_i)−1) / (X−1).
```
It is a plateau of length ℓ_1 with r−1 marked shift differences; overlaps are counted with signs. Its deepest finite-support lift modulo `p^s` is **rN−1 for every 1≤s≤k+1**, the same depth that XOR sees when p=2. At the first finer precision `s=k+2` the exact depth is:
```
rN−N−1       if p=2 and k≥1;
rN−N+N/p−1   otherwise.
```
In particular two equal dyadic phase endpoints retain the binary lift depth modulo four but lose an entire N-step band modulo eight. This is not a generic doubling guarantee for two endpoints in phases of different valuation.

To prove it, set `Z=X^N−1=Y^N+pH(Y)`. Each factor `X^(ℓ_i)−1` is Z times a polynomial whose constant at Y=0 is ℓ_i/N, a unit. So it suffices to find the lowest nonzero degree of `Z^r` and subtract one. The reduction of H modulo p has first degree N/p, by the exact binomial valuations for the prime-power exponent N. For 1≤j≤r, the term
```
binom(r,j) · p^j · H^j · Y^(N(r−j))
```
has scalar valuation k+j−v_p(j). Indeed `binom(r−1,j−1)` is a unit mod p, by `(1+x)^(r−1)=(1+x^r)/(1+x)` in characteristic p with the compatible sign. All nonleading terms vanish modulo `p^(k+1)`. At the next level only j with j−v_p(j)=1 can contribute: j=1 and, only at p=2 when r≥2, j=2. Their least degrees are distinct, strictly decreasing with j, so no cancellation can remove the first term. This determines the first precision break.

## Cross-problem dictionary

This combines the [binary endpoint repair](https://github.com/eliottcassidy2000/math/blob/6e5481dbf5d013f8e2d2e121be1b52c3a0e856b0/research/gilbreath-interior-plateau-compact-lift-and-cyclic-repair.md) with the [marked two-band arithmetic jet](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01c4202c3b7130c639d4042389980f87ee2d73ea/sources/project04-marked-pencil-exact-two-grade-smith-thickness.md) and the [runner's doubled shared path](https://github.com/eliottcassidy2000/math/blob/e518e2d3695a0e7a28d5a9e6c66d6a6e14f8a660/research/lonely-runner-fixed-sixteenth-physical-primitive-bank-no-unit-minor.md). The transfer is exact at the level of operations: keep an integral lift of an endpoint shift in the same coordinate, then multiply the marked shifts before reducing. In the binary local gate the two endpoints feed XOR, but its signed lift carries a coefficient 2; in the iterated packet that coefficient is part of the first live higher jet. Neither result provides global prime-gap control or a shtuka comparison theorem.

```js
const vp=(n,p)=>{let v=0;while(n%p===0){n/=p;v++;}return v;};
function mul(A,B,m){const C=Array(A.length+B.length-1).fill(0n);
 for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)C[i+j]=(C[i+j]+A[i]*B[j])%m;
 return C;
}
function factor(n,m){let c=1n;return Array.from({length:n},(_,i)=>{c=c*BigInt(n-i)/BigInt(i+1);return c%m;});}
for(const p of [2,3,5])for(let a=1;a<3;a++)for(let k=0;k<3-(p===5?1:0);k++){
 const N=p**a,r=p**k;
 for(const s of [1,k+1,k+2]){
   const m=BigInt(p)**BigInt(s);let F=[1n];
   for(let i=0;i<r;i++) F=mul(F,[0n,...factor(N*(1+p*(i%2)),m)],m);
   const d=s<=k+1?r*N-1:(p===2&&k>=1?r*N-N-1:r*N-N+N/p-1);
   if(F.findIndex(x=>x!==0n)-1!==d)throw Error([p,a,k,s,d]);
 }
}
for(const p of [2,3,5])for(let n=1;n<=150;n++)for(let s=1;s<=5;s++){
 const a=vp(n,p), d=a<s?0:p**(a-s+1)-1, m=BigInt(p)**BigInt(s);
 if(factor(n,m).findIndex(x=>x!==0n)!==d)throw Error([p,n,s,d]);
}
```

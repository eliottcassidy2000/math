# Every finite moment of the fixed-total Pollock local product

[Cauchy's uniform fixed-total Haar law](https://github.com/eliottcassidy2000/math/commit/7bed47c15cc5af1c0c4d2494305f35b42bbf00bc) gives the RMS rate for ordinary target windows. Under exactly the same assumptions, for every fixed real k≥2 the same empirical and independent Haar products obey

    W_k ≪_(A,k) 1 / [log X · (log log X)^(1/k)].

Their k-th absolute moments differ by the same bound. More generally this holds jointly in any fixed finite collection of shifted target views whose totals and shifted targets satisfy the same polynomial bound. In the joint Haar comparison the views at one prime use the same base Haar residue; only different primes are independent. It is not a theorem about representation-weighted targets, or about the integer representation count.

## Local moments and the weighted integer tail

Use Cauchy's local estimates and write δ_p=A_(p,3)−1. Then δ_p has exact period mean zero. For fixed integer j≥2, the generic size p^(−3/2) and the p^(−1) bound on at most three residues imply

    E |δ_p|^j ≪_j p^(−j−1),     E |α_p−1|^j ≪_j p^(−j−1).

For even integer k, let Y=c_k log X, Q≤X^(1/4) the finite-level prefix period as in the RMS proof, and G its product. The complete-period mean E_Q G^k is bounded uniformly: each local factor has mean one and Taylor expansion gives E α_p^k=1+O_k(p^-3); the finite-level replacements are uniformly multiplicatively close. As before ||G||∞ is polylogarithmic in Y.

Expand the kth power of Σ_(Y<p≤Z0) δ_p with Z0=X^(1/(12k)). With weight G^k, the complete mean of every term factors by CRT. A prime occurring just once gives zero. Terms whose multiplicities j_i all exceed one are bounded after summing by the product of Σ_(p>Y)O(p^(−j_i−1)). Each sum is O_j(Y^(-j_i)/log Y) by the prime-count bound and partial summation. Since the multiplicities sum to k and there is at least one block, the whole kth moment is O_k(Y^-k/log Y). Incomplete periods contribute at most

    O_k(||G||∞^k Q / X · (Σ_(p≤Z0) p²)^k),

by bounding the period by Q times a p³ factor per occurrence and the norm by O(1/p) per occurrence. This is negligible with the chosen Z0. The exceptional-set Taylor error in log α_p is bounded by Σ p^-3 + Σ p^-2 1_(E_p). For each p≤Z0 the weighted empirical mean E G^k 1_(E_p) is O(1/p) since its complete mean is, and its CRT error is O(||G||∞^k Qp/X). Minkowski's inequality bounds this error in weighted L^k by O_k(Y^(-1−1/k)), plus the smaller generic sum. Above Z0 the pointwise tail is O_(A,k)(Z0^-1/2), as in the RMS proof. Consequently

    ||G Σ_(p>Y) log α_p||_k ≪_(A,k) 1/(Y (log Y)^(1/k)).

The empirical log-tail is pointwise O_A(1) off the omitted exact rays, so exponentiating costs only a bounded factor, not an L∞ power of the prefix. Coupling the prefix CRT residues to Haar contributes O(polylog(Y)(Q/X)^(1/k)).

## Why exponentiating the Haar tail does not lose a logarithm

For the finite Haar tail T=Σ_(Y<p≤R) log α_p, use |e^T−1|^k≤|T|^k(1+e^(kT)). Without the second weight, center each individual log; its mean is O(p^-3) and its j-th absolute moment is O_j(p^(-j-1)). Under the second weight, normalize by E e^(kT)=∏ E α_p^k=O_k(1). The tilted primes remain independent. Their logarithms still have the same bounds: Taylor expansion of α^k log α has first term α−1 of zero untilted mean, with a quadratic error; boundedness and the local positive lower bound control all absolute moments. The same centered multinomial argument under each of these two product measures bounds E|e^T−1|^k by O_k(Y^-k/log Y), uniformly in R. Pass to the infinite tail by convergence and Fatou. Independence of the prefix supplies its bounded kth moment without losing the rate. This exponential tilt is what avoids replacing k by 2k in the logarithmic gain.

The comparison thus holds in one coupling at any fixed finite set of even powers (choose Z0 for the largest power); interpolate L^k between adjacent even powers to obtain the stated real exponents. Uniform kth-moment bounds and Hölder give the moment-difference statement. For several shifted views, use one CRT coupling of the base target residue for the union of their omitted rays and prefix moduli, then apply the scalar estimates to each coordinate. The common within-prime residue is never discarded.

## Exact check

This replay checks the complete-period expansion through order eight for two actual Pollock local counts and six totals. The omitted multinomial terms are exactly the singleton-prime terms.

```js
function K(p,S){
 const a=Array(p).fill(0n),cube=Array.from({length:p},(_,i)=>i*i*i%p);
 for(let i=0;i<p;i++)for(let j=0;j<p;j++)for(let k=0;k<p;k++)for(let l=0;l<p;l++){
 const z=(S-i-j-k-l+4*p)%p;
 a[(cube[i]+cube[j]+cube[k]+cube[l]+cube[z])%p]++;
 }
 return a.map(x=>x-BigInt(p**3));
}
const bc=(n,k)=>k===0||n===k?1n:bc(n-1,k-1)+bc(n-1,k);
let checks=0;
for(const S of [0,1,5,7,11,77]){
 const A=K(7,S).map(x=>x*1331n),B=K(11,S).map(x=>x*343n);
 for(const q of [2,4,6,8]){
  const M=(C,j)=>C.reduce((a,x)=>a+x**BigInt(j),0n);
  let empirical=0n,crt=0n;
  for(let n=0;n<77;n++)empirical+=(A[(6*n+S)%7]+B[(6*n+S)%11])**BigInt(q);
  for(let j=0;j<=q;j++)if(j!==1&&q-j!==1)crt+=bc(q,j)*M(A,j)*M(B,q-j);
  if(empirical!==crt)throw [S,q,empirical,crt];
  checks++;
 }
}
console.log({checks});
```

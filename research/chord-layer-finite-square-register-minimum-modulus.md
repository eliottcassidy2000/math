# The finite chord-layer square reader has a linear, not quadratic, modulus

Extend [Cauchy's first chord-layer decoder](./cauchy-first-chord-layer-chan-pak-totient-decoder.md). At odd m≥5 the named offsets are 0≤j≤J=(m−3)/2, and the label is gcd(m,j). Let M_min(m) be the least arbitrary positive modulus M for which j² mod M determines that label on this interval. No Chinese-remainder factors of M are prescribed. This is a different question from a reader that must work for all integer offsets.

Always M_min>J: if M≤J then 0 and M give the same square residue, but gcd(m,M)<m. Conversely any prime ℓ>2J works, because a collision forces ℓ to divide j−k or j+k, and both have absolute value at most 2J. Thus arbitrary finite moduli are linear, including when the universal p-adic modulus m²/rad(m) is quadratic in m up to a fixed factor.

## Prime m: the optimal finite modulus is asymptotically m/2

Let m be prime. Every nonzero j in the interval has label 1, so the only forbidden collision is with zero. A modulus M works iff its least square-divisible root, R(M)=∏_(ℓ^a||M) ℓ^ceil(a/2), exceeds J. A nonsquarefree M≤2J has R(M)≤M/2≤J. Bertrand's theorem supplies a prime J<ℓ≤2J when J≥2. Therefore the exact optimum is the least **squarefree** integer above J (also valid for J=1 by inspection). The first squarefree number above J lies at distance O(√J): in an interval of that length the multiples of squares have union size at most H Σ_(p)1/p² + O(√J), and the sum is strictly below 1. Hence M_min(m)=m/2+O(√m) along the primes.

## Deep fixed-prime powers: the optimal finite modulus is asymptotically m

Let m=p^e, p odd, e≥2. For any viable M<m with a=v_p(M)≥2, its least square-divisible root is R(M)≤M/p≤J, contradicting the collision test at zero. If a=0 or 1 and the candidate M>J obeys
```
M ≤ m − (p^(a+1)+3)/2,
```
take j=(m−p^(a+1))/2 and k=M−j. Then 0≤j,k≤J, the two squares agree modulo M since j+k=M, and j is divisible by p^(a+1) whereas k has valuation a. This gives the uniform lower bound M_min(m)≥m−(p²+1)/2. Taking a prime just past 2J using the prime number theorem gives M_min(m)≤m+o(m) at fixed p. Thus M_min(m)/m→1 as e grows. In this case just reading more same-prime digits is not optimal: inside the finite window the least power of p remains p^(2e−1), since 0 and p^(e−1) are both actual offsets and have the same square modulo every smaller power.

The finite gain can be visible even on the smallest advertised composite layer: at m=25, modulus 15 already works and is optimal, whereas the universal same-prime precision needs 125. This is not a change in the gcd label or in the first-missing Chan–Pak reduction: only the finite physical observer has changed.

Representative exact optima (computed by checking collisions):
```
m      5  7  9  11  15  21  25  27  49  81  121 125 243 343 625 729 1331 2187
Mmin   2  3  6   5  13  19  15  26  35  78   66 115 241 322 622 727 1298 2186
```

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function minMod(m){
 const J=(m-3)/2;
 for(let M=J+1;M<=2*m;M++){const a=new Int32Array(M);let ok=true;
  for(let j=0;j<=J;j++){const r=j*j%M,g=gcd(m,j);if(a[r]&&a[r]!==g){ok=false;break;}a[r]=g;}
  if(ok)return M;
 }
 throw Error("bound");
}
const ms=[5,7,9,11,15,21,25,27,49,81,121,125,243,343,625,729,1331,2187];
if(ms.map(minMod).join()!=="2,3,6,5,13,19,15,26,35,78,66,115,241,322,622,727,1298,2186")throw Error("table");
```

Three comparisons: [the prime sevenfold seam](./hardy-chorded-circle-wedge-prime-sevenfold-seam.md) retains the carry of a fixed modulus; [the physical address anchor](./square-sum-cycle-deletion-joint-fault-size-34-anchor-threshold.md) shows why changing the available observable changes the budget; [the Goldilocks tail of the scaled Gilbreath folds](./gilbreath-depth118-full-fold-fans-at-the-two-first-extremizers.md) also separates a fixed finite window from an unrestricted scan. This does not determine whether any new Chan–Pak value exists.

# Ramification makes the free-norm Pollock density grow linearly in moment order

This answers the ternary version of the [free-norm collision-moment question](https://github.com/eliottcassidy2000/abstract-structures/blob/8771a1cd9a6878b7c3e9c1eb214d16b31bf75cd0/concepts/pollock-local-vs-global/shared-target-free-norm-all-moments.md). Sample the shared sum h, center a, and the two **marked** Eisenstein coordinates independently and uniformly modulo 3^k. Work in the [corrected shared-index coordinates](https://github.com/eliottcassidy2000/math/blob/a62fbc953c9fec1b0df9fbed282f3e6a9108b190/research/nemenyi-pollock-variable-norm-ternary-local-image.md):
```
d=a(N−B_h(a)),   N=u²−uv+v²,   B_h(a)=19a²−8ha+h².
```
For the registered pair (h,d), the exact peak of density relative to a uniform pair is **1+4k/3**. For the unregistered target pair (T,O) modulo 3^k, retaining and averaging the hidden ternary digit of h, the exact peak is **(4k−1)/3**. For either density g_k, every fixed moment is bounded uniformly in k, and
```
lim_(r→∞) [sup_k ||g_k||_r]/r = 4/(3 e log 3).
```
Thus the worst-depth L^r norm grows linearly with r, not quadratically as at the split primes. This counts marked input collisions in a modular chart, not actual representations at an exact height.

## The ramified norm sampler

The invertible change in the marked coordinates gives N=X²+3Y² with X,Y independent and uniform. The summands have opposite valuation parities, so P(v₃N≥m)=3^−m. At exact valuation m, the leading unit is necessarily 1 modulo 3. All residues with that valuation and leading unit are uniform: simultaneous scaling of X,Y by a unit square root acts transitively on the allowed norm residues. Thus modulo 3^k the density of N is 2 on allowed nonzero values and zero on the other nonzero values, while it is 1 at the zero residue. There is no growing valuation multiplier in this sampler.

## Registered peak and moments

At a center layer v₃(a)=j<k, the layer has weight (2/3)3^−j. To hit d it requires 3^j|d and tests the norm modulo 3^(k−j); division by a increases the density by at most 2·3^j. Thus each layer contributes at most 4/3, and a=0 contributes exactly one unit of density at d=0. In particular
```
g_k(h,d) ≤ 1 + (4/3)(1+min(v₃(d),k−1)).
```

For equality take h a unit and d=0, k≥2. Indeed
```
19 B_h(a)=(19a−4h)²+3h².
```
The multiplier 19 is a square unit. Hence B_h(a) is a norm, always of valuation 0 or 1. For j=0 the remaining precision k≥2 sees it as nonzero. For j≥1 it is a unit, so every available precision sees a nonzero norm of density exactly 2. Each layer and a=0 reach their maxima. At k=1 take h=0 instead: both unit centers then have unit B_h(a).

Under a uniform output d, the valuation tail is P(v₃(d)≥m)=3^−m until depth k. This proves the uniform moment bound and yields the upper L^r constant by the exponential moment asymptotic (equivalently, comparing Σ 3^−m(m+C)^r to the Gamma integral). Conversely, when h is a unit and d is divisible by 3^m, for k≥m+2 the first m−1 center layers still see the same leading norm digit as for d=0. Thus on a set of uniform measure (2/3)3^−m the density is at least (4/3)(m−1). Choosing m nearest r/log 3 gives the matching constant.

## Averaging the hidden digit

When only (T,O) mod 3^k is observed, h is fixed only modulo 3^k, and its next digit cycles the value of (h³−h)/6 through the three top ternary digits. B_h(a) does not change mod 3^k. The unregistered density therefore averages the registered density over d,d+3^(k−1),d+2·3^(k−1). The first k−1 center layers still contribute at most 4/3 each. The last layer and center zero combined have weight 3^−(k−1) and output only d≡0 mod 3^(k−1); after averaging the top digit their combined contribution is exactly 1 there. Hence the upper bound is (4/3)(k−1)+1. It is attained on the class of d=0 with unit h for k≥3, since averaging changes none of the required leading norm digits in the first k−1 layers. At k=2 use h=0, and k=1 is uniform. Jensen passes the upper moment bound to the averaged density, and the same deep-divisibility cylinder gives its matching lower constant.

```js
const mod=(x,m)=>(x%m+m)%m;
for(let k=1;k<=4;k++){
 const q=3**k,N=Array(q).fill(0);for(let u=0;u<q;u++)for(let v=0;v<q;v++)N[mod(u*u-u*v+v*v,q)]++;
 let max=0,hidden=0;for(let h=0;h<q;h++){
  const C=Array(q).fill(0);
  for(let a=0;a<q;a++)for(let n=0;n<q;n++)C[mod(a*(n-19*a*a+8*h*a-h*h),q)]+=N[n];
  for(let d=0;d<q;d++){max=Math.max(max,C[d]);hidden=Math.max(hidden,C[d]+C[(d+q/3)%q]+C[(d+2*q/3)%q]);}
 }
 if(3*max!==(4*k+3)*q*q||hidden!==(4*k-1)*q*q)throw Error([q,max,hidden]);
}

```

A split-prime norm fiber and a ramified norm fiber can impose comparable residue support restrictions while assigning very different weights to the surviving targets. The registration digit changes the exact finite-depth peak here, but not the linear-in-r growth.

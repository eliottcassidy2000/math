# Beal’s undefined reports: exact lifetimes and an all-cutoff aliquot law

The four counts p−2, p+2, p, p+4 refer to the **singular curve of two compatible reports**, not four ordinary coordinates on one sphere. Keep that curve separate from its projective-line normalization, the degree-12 cover, and the order-36 normal closure. Inputs: [the octal point count and zeta correction](https://github.com/eliottcassidy2000/math/blob/24362bdf8dc5bafd61294cb1943236de2b76e0a5/research/beal-joint-cover-node-frobenius-and-octal-point-count.md), [the parallel prime-power total](https://github.com/eliottcassidy2000/math/blob/b9c06e980090c5717e5d80c566a0b045c4fe928d/research/beal-node-wedge-prime-power-jets-and-aliquot-clocks.md), and [the published Beal frequency profiles](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/build/main.tex#L1153-L1174). We compute which *same reports* survive an increase in precision, and an independent all-cutoff divisor formula for the overlap. Neither requires a height inequality.

## 1. Poles, branch marks, and the lifetime of a table entry

An ordinary pole is a well-defined point at infinity. At a node of the compatible-report curve the inverse to the sphere is a different problem: one must specify a branch, and there can be two rational branches or no rational branch. This is the arithmetic version of retaining a degenerate relation rather than assigning a value to an undefined operation. Compare the [archived marked Riemann-sphere mirror](https://github.com/eliottcassidy2000/math/blob/8b64c968f423a3b237d78dce1e41edd9beb2ae1f/05-knowledge/results/riemann_sphere_triangle_signature_20261208/README.md) and the [literal wrapped multiplication-table seams](https://github.com/eliottcassidy2000/math/blob/d902da1e06afb9dd35bc995545dce4525fb8925d/research/collatz-table-overlap-along-arcs-and-the-mod19-seam.md). A modular equal-entry report in that Collatz chart does not by itself give an actual trajectory meeting.

For the Beal curve put A=(1+d)^4, K=64d(1−d)^2, Y=2Ax+K−2A, and H(d)=(1−d)(d²−6d+1). Completing the square gives
```
Y² = K(K−4A) = −256d H(d)².
```
At each rational node of an odd prime, d lifts to a simple p-adic root d₀ of H, and A and d₀ are units. Use H(d) as the first local coordinate and Y/16 as the second, then divide the latter by the square root of d/d₀ congruent to 1. The exact integral normal form is y²=−d₀u², valid also at 3. A split node becomes ab=0 by an invertible linear change; a nonsplit node remains y²−εu²=0 with ε a nonsquare unit. The rational node count is t=2+χ_p(2); all t are split when χ_p(−1)=1, and otherwise all are nonsplit. At the two extra rational nodes d₀=(1±√2)², so the split sign is the same as at d₀=1.

**Read direction matters.** Fix a level r≥1 and a further depth h≥0. Count the distinct solutions in the node's residue neighborhood modulo p^r which extend to at least one solution modulo p^(r+h), rather than counting all solutions upstairs.

- **Split.** If either factor a,b is 0 modulo p^r, the report extends indefinitely. Otherwise write i=v_p(a), j=v_p(b), both between 1 and r−1. The valuations cannot change on lifting, so the exact criterion is i+j≥r+h. Consequently the extension image has cardinality
```
S_p(r,h)=2p^(r−1)−1 + (p−1)² Σ_(0≤k≤r−h−2) (k+1)p^k.
```
For fixed i+j=ℓ≥r there are 2r−1−ℓ choices of ordered valuations, and the size of each product of shells is (p−1)²p^(2r−ℓ−2). These are **literal zeros of a wrapped product** modulo p^(r+h), not actual products equal to zero. Exactly the axis reports come from a marked rational branch.
- **Nonsplit.** The two leading terms cannot cancel at a tied valuation. The exact criterion at depth r+h is that both entries can be chosen divisible by p^ceil((r+h)/2). Thus the extension image has cardinality
```
N_p(r,h)=p^[2 max(0,r−ceil((r+h)/2))].
```
Only the origin report extends indefinitely. It is still a report with *no* rational branch over the base ring, not a report whose branch has been found.

At h=0 these recover the known prime-power counts: the split node contributes p^(r−1)[1+(r−1)(p−1)], the nonsplit node p^(2 floor(r/2)). To get the global image on the report curve, add its smooth term p^(r−1)(p+1−2t_s), with t_s the number of split rational nodes. At h≥r−1 the two local image counts stop falling. At a split node the fraction of uniformly sampled modulo-p^r reports that genuinely admit a rational branch is
```
(2−p^(1−r))/(1+(r−1)(p−1)) ~ 2/((p−1)r).
```
At a nonsplit node even the only indefinitely liftable report lacks a rational branch. Thus increasing raw table precision alone does not turn a large collection of modular zeros into a supply of legitimate sphere witnesses.

For odd composite moduli all the finite counts and reduction-image counts factor by CRT, prime power by prime power. A single Jacobi sign is not sufficient: modulo 35 the actual report count is C(F₅)C(F₇)=5·11=55, not 35+2, which is what treating 35 as one prime of octal type 3 would suggest. The zero-product/valuation marks, not only a residue-class sign, are the right transfer to the odd tables.

## 2. An all-cutoff aliquot law behind the overlap

This is not just selecting the divisors 10,2,1 of 20. Let p be prime, m≥1, and p^m≤L<p^(m+1). Use a profile of multiplicity A on [1,p) and multiplicity 1 on [p,L), with the source weighting dz/z². This is the paper's D-profile at p=2,A=2,L=5, and a defined deformation otherwise, not the paper's profile at all other primes.

For a base frequency u∈[1,p), the upper slot j≥1 sees exactly A+j−1 lower layers. The complete slots are j=1,…,m−1; the final slot occupies 1≤u<L/p^m. In the paper’s scalar-contact formula each pair ending at j carries p^(−j). Thus the total contact divided by log p is exactly
```
C_{p,A}(L) = ((A−1)/p) + s(p^m)/p^m − (τ(p^m)+A−2)/L,
```
where s is the aliquot sum and τ the divisor count. Indeed summing the complete slots gives (1−1/p)Σ_(j=1)^(m−1)(A+j−1)p^(−j), and the last gives (A+m−1)p^(−m)(1−p^m/L); evaluate the arithmetic-geometric series. The aliquot contribution is the complete prime-power shell, and the divisor-count term prices the partially retained last slot. This is a structural comparison of **whole families** of weights.

For A=2 and p=2 this reads 1/2+s(4)/4−τ(4)/L=1/2+3/4−3/L on 4≤L<8. At L=5 it gives 1/2+3/20 exactly. The independent marked proper-divisor read on 4q gives 1/2+(1+2)/(4q). Setting q=L, the two agree in this band only at q=5. There is thus a general formula linking the weights to aliquot sums, but *this* matching of divisor slots and window slots is isolated, not a group-orbit identity. The same divisor support/weight distinction was important in the [archived aliquot cyclotomic and 20q calculation](https://github.com/eliottcassidy2000/math/blob/619490f80f1f7953cbf1e44009ae8a2855cec7d4/research/sixty-aliquot-cyclotomic-finite-part.md).

## 3. What 36 and 1728 do, and what they do not do

In the [parallel CM dictionary](https://github.com/eliottcassidy2000/math/blob/5960c5b527990d448b2486a01ac6039f898b4438/research/beal-four-offsets-aliquot-and-cm-quarter-turn.md), the j=1728 elliptic curve E has the same group E[3]⋊C₄ as the [36-element geometric monodromy](https://github.com/eliottcassidy2000/math/blob/a6f779cceab7d07b4d1b2d8d0f5135b11efb3465/research/beal-six-flag-integral-symmetry-and-twelve-cover-monodromy.md), but it is a different covering: the CM model has indices (4,4,2), the Beal model (4,4,3). At degree 36, replacing the branch contribution 1−1/2 with 1−1/3 adds exactly 6 to 2g−2, accounting for genus one versus genus four. Neither cover selects the frequency cutoff five.

There is also a precise divisor-support contrast: 36=2²·3² and 1728=2⁶·3³. The normalized aliquot ratios differ by 89/216, because the new reciprocal divisors contribute two disjoint strips:
```
(15/64)(13/9) + (127/64)(1/27) = 89/216.
```
The first strip extends the dyadic exponent and retains the old 3-primary shell; the second uses the new dyadic shell and adds exactly the new 3-primary layer. This is ordinary divisor arithmetic (same marked overlap principle, different weights), not a Frobenius trace or a claim about the subgroup lattice of the group of order 36.

## Exact replay
```js
const A=require('node:assert/strict');
const pow=(p,k)=>p**k;
function predicted(p,r,h,nonsplit){
 if(nonsplit)return pow(p,2*Math.max(0,r-Math.ceil((r+h)/2)));
 let v=2*pow(p,r-1)-1;
 for(let j=0;j<=r-h-2;j++)v+=(p-1)**2*(j+1)*pow(p,j);
 return v;
}
let checks=0;
for(const p of [3,5,7])for(const n of [false,true]){
 const d=Array.from({length:p-1},(_,i)=>i+1).find(a=>!Array.from({length:p},(_,i)=>i*i%p).includes(a));
 for(let r=1;r<=4;r++)for(let h=0;h+r<=4;h++){
  const Q=pow(p,r+h),q=pow(p,r), seen=new Set();
  for(let u=0;u<Q;u+=p)for(let v=0;v<Q;v+=p)
   if((n?u*u-d*v*v:u*v)%Q===0)seen.add((u%q)*q+v%q);
  A.equal(seen.size,predicted(p,r,h,n));checks++;
 }
}
function sigma(p,m){let s=0;for(let i=0;i<m;i++)s+=pow(p,i);return s;}
let windows=0;
for(const p of [2,3,5,7])for(let m=1;m<=4;m++)for(const L of [pow(p,m),pow(p,m)+1,pow(p,m+1)-1])for(let b=1;b<=4;b++){
 // The denominator p^m*p*L clears every frequency integral.
 const M=pow(p,m),den=M*p*L;
 let a=0;
 for(let j=1;j<m;j++)a+=(b+j-1)*(p-1)*den/pow(p,j+1);
 a+=(b+m-1)*(den/M-den/L);
 const c=(b-1)*den/p+sigma(p,m)*den/M-(m+b-1)*den/L;
 A.equal(a,c);windows++;
}
console.log({checks,windows,splitAt7r4:[0,1,2,3].map(h=>predicted(7,4,h,false)),nonsplitAt7r4:[0,1,2,3].map(h=>predicted(7,4,h,true))});
```
The replay checks 60 exact lift-image counts and 192 choices of frequency windows. It supplements, not replaces, the normal-form and finite-sum proofs.

# The active-wheel density ratio has mean log 4/5

[Lagrange's two-term Prouhet density](https://github.com/eliottcassidy2000/math/blob/b3fc10204c1f4e905c463d8fb7023bf9b6995a2c/research/lagrange-gilbreath-prouhet-drift-density-beyond-forced-primes.md) has the same asymptotic main terms whether zero drift is allowed at unforced primes or forbidden. The difference nevertheless has a nontrivial finite-scale law in average. Write ρ(m) for the full-period density among multiples of the forced product and ρ*(m) for the density with every relevant unforced prime active. Then
```
(1/X) Σ_{1≤m≤X} log(ρ(m)/ρ*(m)) → 4/5.
```
Here the mean is in **block count** m, not across starting phases, and the logarithm is natural. It is not a pointwise assertion, nor is exp(4/5) an arithmetic mean of density ratios. The source of the extra mass is only the primes p≡±4 mod 9 close to p=(9/5)m, even though the larger common density exponent involves all three paired classes. This remains a prime-wheel estimate, not a prime realization.

## A boundary layer of one gap profile

Use Lagrange's notation: N_p(m) counts the admissible nonzero slope residues, so each unforced prime p≤12m+2 contributes log(1+1/N_p(m)); forced primes are omitted. The scaled gap profiles g_r(x), with r=p mod 9, have maxima and plateau data
```
r up to sign     max g_r     measure of plateau at the maximum
1                1/3         1/18
2                2/9         5/18
4                5/9         0
```
For r=4 the maximum is crossed on exactly two nonconstant edges, of absolute slope 2 and 4. Thus sufficiently close below the maximum,
```
meas{x:g_4(x)>5/9−t} = (1/2+1/4)t = 3t/4.
```
These are exact finite affine facts, not numerical integrations. The rational grid proof of [our fixed-drift optimum](https://github.com/eliottcassidy2000/math/blob/795876984946cb557b9f142ddcbd57900557ce2c/research/heraclitus-gilbreath-prouhet-global-fixed-drift-optimum-five.md) applies: crossings of ordered points and of affine gap lengths are on the denominator-7560 grid. The certificate below counts the flat cells and the adjacent edge slopes exactly.

Away from an O(1)-wide band in m about each forced cutoff (Cauchy's explicit cutoff, or directly the uniform adjusted-gap bound), the first two profiles give N_p(m)≥c p until they are forced. Their total summed contribution per p over m≤X is O(1): there are O(p) relevant m and each contributes O(1/p) except for O(1) cutoff values. For class ±4, set d=(5/9)p−m. Whenever C≤d≤ε p for a fixed sufficiently small ε>0 and sufficiently large absolute C, the uniform O(1/p) grid/adjusted-gap discrepancy yields
```
N_p(m) = (3/4)d + O(1).
```
All these primes are unforced in this range. For larger d the acceptance is bounded below, so the total contribution from that range is O(1) per p. For d<C, only O(1) unforced m can occur and each contributes at most log 2.

## Reverse the two sums

If p≤(9/5)X and p is in class ±4, its positive d range fits below m=X. Summing log(1+1/N_p(m)) over m is therefore (4/3)log p+O(1); use the shifted harmonic sum over C≤d≤ε p and a summable O(d^(-2)) error. All other paired classes contribute O(1) per prime. For p>(9/5+δ)X through 12X+2, with fixed δ>0, d is a positive fixed fraction of p whenever the prime is relevant, so their total is O_δ(X/log X). In the remaining interval ((9/5)X,(9/5+δ)X], each contributes O(log p), bounding the sum by O(δX)+o(X) by the fixed-class prime number theorem. Now let δ→0.

The Chebyshev sum in the two classes ±4 among the six unit classes modulo 9, truncated at (9/5)X, is (3/5+o(1))X. Multiplying by 4/3 and dividing by X proves the stated constant. The finitely many small primes affect only the vanishing remainder.

```js
const Q=7560,A=[0,2,2,4,3,4,2,2,0],B=[0,2,3,2,4,4,2,2,0];
const C=A.flatMap((a,i)=>a===B[i]?[[i,a]]:[[i,a],[i,B[i]]]);
function gap(v,j){
 const x=C.map(([i,a])=>(i*v*(Q/9)+a*j)%Q).sort((a,b)=>a-b);
 return x.reduce((g,t,i)=>Math.max(g,(x[i+1]??x[0]+Q)-t),0);
}
const cert=[];
for(const v of [8,4,2]){
 const a=Array.from({length:Q+1},(_,j)=>gap(v,j)),h=Math.max(...a);
 let flat=0,edge=[];
 for(let j=0;j<Q;j++){
  const x=a[j],y=a[j+1];
  if(x===h&&y===h)flat++;
  else if(x===h||y===h)edge.push(Math.abs(x-y));
 }
 cert.push([h,flat,edge.sort((a,b)=>a-b)]);
}
if(JSON.stringify(cert)!==JSON.stringify([[2520,420,[2,2,2,2]],[1680,2100,Array(16).fill(2)],[4200,0,[2,4]]]))throw Error('envelope');
```

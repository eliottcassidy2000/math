# Unequal four-ramp cap coverage: the ramified prime changes the constant

In [Fermat's unequal-peak count](https://github.com/eliottcassidy2000/math/blob/1f7393023357ebd2d606850eac1f502ce67a6527/research/fermat_gilbreath_unequal_ramp_norm_orbit_log_deficit_20261214.md), take full-gap cap B=2X with N≤X≤2N and require b≥c>0, b,c≤X, and b²+c²−z²=1. The deficit from 2B is 4(X−b)+2(b−c)+4. This note counts *distinct caps from above* in that norm template, before imposing any odd wheel.

Put C=L(1,χ₈)/ζ(2)=log(1+√2)/(√2 ζ(2))=0.3788755140… . For 4≤D≤N/2 the number of caps with deficit at most D is bounded above by
```
(C/12) D² log D + O(D²),    C/12 = 0.03157295950… .
```
The weighted ideal count supplying this bound has an exact leading term. There is no claim of an asymptotic for the cap count itself; multiple marks can pay for the same cap, and most ideals need not contribute in the chosen box. The exponent obstruction remains the square-root scale up to a logarithm.

## Exact mean: even and odd imbalances contribute equally

Let h=b−c. With s=b+c, the mark α=s+z√2 has norm 2−h². For h≥2, every odd prime dividing h²−2 splits in Q(√2), by the square root given by h. If h is even, 2 divides the norm to valuation exactly one and is ramified. Consequently the number a(h) of integral ideals having absolute norm h²−2 is
```
a(h) = τ(h²−2)            if h is odd;
a(h) = τ(h²−2)/2          if h is even.
```
This is an ideal count, not yet an orbit count. The imbalance values 0 and 1 contribute bounded terms to the mean.

Write ρ(q) for the number of roots of x²=2 mod q. The Euler series is ζ(s)L(s,χ₈)/ζ(2s): at odd split p its factor is (1+p⁻ˢ)/(1−p⁻ˢ), inert factors are one, and at 2 it is 1+2⁻ˢ. In particular
```
Σ_{q≤H} ρ(q)        = C H + O(√H log(2H));
Σ_{q≤H, q odd} ρ(q) = (2C/3) H + O(√H log(2H)).
```
For an elementary proof expand ρ=(1*χ₈)*μ_square, with μ_square(d²)=μ(d) and zero otherwise. The hyperbola method for 1*χ₈ and bounded partial sums of χ₈ gives L(1,χ₈)H+O(√H); convolution then gives the first line. For the second, restrict all convolution variables to odd values. The partial sums of the odd-square character are unchanged, the count of odd integers contributes 1/2, and the square-divisor factor becomes 1/(ζ(2)(1−2⁻²)), yielding the factor 2/3. Partial summation gives harmonic main terms C log H and (2C/3) log H, each with O(1) error. The classical quadratic-divisor context is [Lapkova's article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6060981/); the parity split below is included in full.

For h≥2, floor(sqrt(h²−2))=h−1 and the norm is never square. Pair divisors exactly:
```
τ(h²−2) = 2 Σ_{q<h} [h²=2 mod q].
```
On summing over h≤H the exclusion h≤q has total O(Σρ(q))=O(H) cost, as does incomplete periods. For odd q exactly half the roots' lifts have even h. For even q all roots have even h. Therefore
```
Σ_{h≤H, h even} τ(h²−2) = (4C/3) H log H + O(H);
Σ_{h≤H, h odd}  τ(h²−2) = (2C/3) H log H + O(H).
```
The ramified factor 1/2 in a(h) makes the leading ideal contributions equal. Their sum is (4C/3)H log H+O(H). The value of L(1,χ₈) follows from integrating (1−x²)/(1+x⁴) on [0,1], by expanding the character series.

## At most one generator per ideal in the dyadic cap band

Use z≥0. Any eligible peak pair has s≥2N−D≥3N/2, s≤4N, h≤D/2 and α=s+√(s²−2+h²). Thus for N≥4,
```
3N−1 ≤ α ≤ 33N/4.
```
The ratio of two such positive generators of the same ideal with the same signed norm is a positive norm-one unit u. If its ratio is between 1 and 3, the integer real coordinate (u+u⁻¹)/2 lies in (1,5/3], impossible. The band ratio is at most 3, so each ideal supplies at most one eligible mark. No class-number assumption is needed for this upper bound.

A mark with imbalance h covers at most (D−2h)/4 caps, from b through b+floor((D−2h−4)/4). Let A(H)=Σ_{0≤h≤H}a(h), with a(0),a(1) any fixed valid upper bounds. Integrating the weighted count gives
```
Σ_h a(h) (D/4−h/2)_+ = (1/2) ∫_0^(D/2) A(t) dt
                     = (C/12) D² log D + O(D²).
```
This leaves both the shortest fifth ramp and the actual-prime problem outside the claim.

Three archive moves guided the calculation: [opposed Pell charts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-norm-separation-of-opposed-quadratic-charts.md) keep the signed norm; [unit quotients](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/divisor-symmetry-unit-quotient) replace a bounded multiplicity by one per ideal; [height-volume envelopes](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/height-volume-envelope) price the actual cap interval instead of uniformly charging D.

## Finite replay of the parity split

Each row below is [H, divisor totals (even, odd), ideal totals (even, odd)] for 2≤h≤H.

```js
function audit(){
  function primes(H){
   const p=[],bad=new Uint8Array(H+1);
   for(let i=2;i<=H;i++)if(!bad[i]){p.push(i);for(let j=i*i;j<=H;j+=i)bad[j]=1;}
   return p;
  }
  function count(H){
   const p=primes(H),tau=[0,0],ideals=[0,0];
   for(let h=2;h<=H;h++){
    let n=h*h-2,a=1;
    for(const q of p){if(q*q>n)break;if(n%q===0){let e=0;while(n%q===0){e++;n/=q;}a*=e+1;}}
    if(n>1)a*=2;
    tau[h%2]+=a;
    ideals[h%2]+=h%2?a:a/2;
   }
   return [H,tau,ideals];
  }
  return [128,1024,8192,65536].map(count);
}
if(JSON.stringify(audit())!=="[[128,[390,204],[195,204]],[1024,[4232,2196],[2116,2196]],[8192,[42370,21906],[21185,21906]],[65536,[408004,209804],[204002,209804]]]")throw Error("parity count");
```

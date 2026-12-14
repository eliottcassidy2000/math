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

## Marked extension: every fixed imbalance phase has its own exact constant

The unconditioned mean and cap constant were also reached in [Hardy's independent full-unit-band count](https://github.com/eliottcassidy2000/math/blob/85685bea9ecf6e11860c9ab5e0c18d79f37cc81b/research/hardy_unequal_pell_norm_mark_density_exact_mean_20261214.md). A fixed local phase does **not** in general retain its uniform share of that mass.

Take any fixed even M and a residue class r mod M. Then
```
Σ_{h≤H, h=r mod M} a(h)
   = (4C/(3M)) · W_M(r) · H log H + O_M(H).
```
Only odd split primes dividing M contribute to W_M. At one such prime p let v=v_p(M), j=min(v,v_p(r²−2)); multiply the weight by
```
[(p−1)/(p+1)] × [j+1 + [j=v]/(p−1)].
```
Inert primes contribute 1. Every marked 2-adic phase, of any fixed precision, contributes the same after the ramification discount. For example at M=14 the mod-7 roots r=±3 have weight 13/8, and the five other mod-7 classes have weight 3/4, for either parity. A root class therefore has 13/6 times the leading ideal mass of a nonroot class. If a wheel restriction independently confines h to a union R of classes, the upper cap constant becomes C/(12M) times the sum of W_M(r) over R; this is not a claim that such a congruence suffices for the wheel.

**Proof.** In the smaller-divisor sum fix q. Let R_r(q) count its roots congruent to r modulo gcd(M,q). Their union with the given phase has R_r(q) progression classes modulo lcm(M,q). Consequently the per-h harmonic weight, apart from 1/M, is w_r(q)=gcd(M,q)R_r(q), which is multiplicative in q. For q=p^e the harmonic term w_r(p^e)/p^e is 1 up to e=j at an odd split marked prime: one lifted root survives the congruence and gcd(M,q)=p^e. If j<v, no further powers survive; if j=v then the unique root lift gives the tail sum 1/(p−1). The unmarked local harmonic factor is (p+1)/(p−1). At 2 the factor is 2 for an even class and 1 for an odd class, compared with 3/2 before marking. Multiplying by the divisor-to-ideal factor (1/2 for even, 1 for odd) gives a common 2/3.

For clarity, the finite local harmonic ratios also give the summatory estimate: the Dirichlet series for w_r differs from the series for ρ by a finite product of prime-local power series analytic for |p⁻ˢ|<1. Their coefficient Dirichlet convolution with ρ is absolutely summable at any fixed positive real s. The previous root summatory estimate thus transfers with the residue multiplied by the product of the ratios at s=1, and with O_M(√x log(2x)) error. Counting incomplete phase periods and excluding h≤q both cost at most O(Σ_{q≤H}ρ(q))=O(H): there are at most ρ(q) progression classes, each with period at least q. Finally multiply by the paired-divisor factor 2 and the ideal discount noted above. This gives the displayed mean without treating the imbalance phase as independent.

The exact integer replay below verifies modal totals for H=65,536, indexed by r=0,...,13; the enriched classes have r mod 7 in {3,4}.

```js
function phaseAudit(){
  function primes(H){
   const p=[],bad=new Uint8Array(H+1);
   for(let i=2;i<=H;i++)if(!bad[i]){p.push(i);for(let j=i*i;j<=H;j+=i)bad[j]=1;}
   return p;
  }
  
  const H=65536,M=14,P=primes(H),A=new Array(M).fill(0);
  for(let h=2;h<=H;h++){
   let n=h*h-2;if(!(h&1))n/=2;
   let a=1;
   for(const q of P){if(q*q>n)break;if(n%q===0){let e=0;while(n%q===0){e++;n/=q;}a*=e+1;}}
   if(n>1)a*=2;
   A[h%M]+=a;
  }
  return A;
}
if(JSON.stringify(phaseAudit())!=="[22928,23508,22786,46198,44868,23376,22790,23498,22936,23550,44810,46100,22884,23574]")throw Error("marked parity count");
```

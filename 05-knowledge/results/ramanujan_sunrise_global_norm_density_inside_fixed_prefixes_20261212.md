# How many fixed local sunrise heights are rational Eisenstein norms?

2026-12-12. **Unconditional, for a fixed finite prime bank.** [Nemenyi's example](https://app.slack.com/archives/C0CR5PHT4LR/p1797049532600499) shows there are false positives beyond any dyadic and ternary precision. The asymptotic below says that in *every admissible fixed pair of nonzero local height boxes*, almost all integer heights are false positives for the rational norm model. It counts that model only, not rational collisions on the sunrise cubic. In particular the [global reciprocal isogeny](hadamard_sunrise_reciprocal_quotient_global_parameter_involution_20261212.md) does not identify this count with rational points. The [positive-lift counterexample](hadamard_sunrise_positive_global_lifts_need_not_be_global_norms_20261212.md) goes further: being a rational Eisenstein norm is **not necessary** for a genuine positive sunrise lift, even arbitrarily deep in the two local disks. Thus the density below is not an upper bound for positive rational lift heights.

## The fixed-box law

For a positive integer n let f(n) indicate that n is a norm from Q(√−3). The inert-prime criterion is equivalent to integral Eisenstein representation for integer n, by unique factorization (see [Fouvry et al., Proposition 6.2(ii)](https://www.impan.pl/shop/en/publication/transaction/download/product/112410#page=15)). Let
```
 C = [(2√3)^(-1) ∏_(p≡2 mod 3) (1−p^(-2))^(-1)]^(1/2).
```
This is the total norm-count constant: Σ_(n≤x) f(n) ∼ Cx/√log x.

Take a fixed modulus M divisible by 3 and a fixed positive integer D supported only on primes dividing M. Consider candidates n=Dm with m≡a mod M, (a,M)=1. This fixes all the valuations at p|M and one unit class at each of the screened primes. If a≢1 mod 3 or D has an odd exponent at an inert prime, there are no norms in this progression. Otherwise, among candidates n≤X the proportion of norms is asymptotic to
```
       2C · ∏_(p|M, p≡2 mod 3) (1+1/p) / √log X.
```
The exponents in D and M and the remaining permitted unit digits do not affect the leading constant. Adding a fixed split prime neither helps nor hurts that conditional proportion. Adding a fixed inert prime and requiring an even valuation raises the leading constant by 1+1/p, but does not change the decay exponent.

For H=T−9=2n the deep dyadic box requires v₂(H) odd, and at 3 the nonzero ramified box requires leading ternary digit 2. A pair of fixed admissible height balls at those primes fixes D and a single such unit class for a modulus supported on 2 and 3. The relative proportion of rational norm heights is therefore 3C/√log X, whether the balls carry many more observable digits or just the first allowed digits. The same holds for any individual fixed dyadic ratio prefix and fixed ternary marked prefix with nonzero visible height and compatible integer height balls, using the [dyadic distances](hadamard_sunrise_dyadic_radial_angular_forced_sign_carry_20261212.md) and [ternary distances](ramanujan_sunrise_radial_angular_prefix_product_20261212.md). The balanced prefixes with infinitely many allowed valuations and banks growing with X are not covered by this fixed-box statement.

## Proof

Write χ₀ for the nontrivial character mod 3 and use Dirichlet characters χ modulo M. The Euler product for Fχ(s)=Σ f(m)χ(m)m^(−s) gives
```
 Fχ(s)^2 = L(s,χ)L(s,χχ₀)
           · ∏_(p∤M, p≡2 mod 3) (1−χ(p)^2 p^(−2s))^(−1).
```
Indeed at a split prime the two degree-one factors agree, whereas at an inert prime their product retains one of the two degree-two factors. The missing ramified prime is already in M. The only characters with a half-pole are the principal character and the induced χ₀. Their sums are literally identical because a norm coprime to 3 is 1 mod 3. For the other characters the two L-functions have no pole and the product gives an analytic branch in the standard fixed-modulus zero-free region, with the squared-prime Euler product absolutely convergent there near Re(s)=1. Equivalently, the prime average with logarithmic weight is αx+O_{M,A}(x/log^A x) for every fixed A, with α=1/2 in the two exceptional cases and zero otherwise. [Selberg–Delange for complex multiplicative coefficients, as stated by Granville and Koukoulopoulos](https://dms.umontreal.ca/~koukoulo/documents/publications/LSD.pdf#page=2), gives main term of order x/√log x for the former and o(x/√log x) for the latter (the leading reciprocal-Gamma factor vanishes at α=0).

For the unrestricted product, squaring against ζ(s)L(s,χ₀) leaves the factor (1−3^(−s))^(−1) and one extra degree-two factor at each inert prime. The half-pole coefficient divided by √π is C, using L(1,χ₀)=π/(3√3). Removing primes in M multiplies C by
```
 E_M = ∏_(p|M, p=3 or p≡1 mod 3) (1−1/p)
       · ∏_(p|M, p≡2 mod 3) (1−1/p²).
```
Character orthogonality gives the norm count in one allowed residue class as (2CE_M/φ(M)) · (X/D)/√log(X/D). The total candidate count is X/(DM)+O(1). Their ratio yields the claimed product since M/φ(M)=∏_(p|M)(1−1/p)^(−1). This is a density comparison for a *fixed* modulus, not a GRH assumption or a uniform moving-modulus claim.

## Exact finite check

Compare direct enumeration of the integral binary form to the inert-exponent test for all 100,000 initial positive integers. The latter counts 20,091 norms, 9,502 coprime to 6; all 9,502 lie in the allowed ternary unit class.

```js
const N=100000,b=Math.ceil(Math.sqrt(4*N/3)),seen=new Uint8Array(N+1);
for(let x=-b;x<=b;x++)for(let y=-b;y<=b;y++){
 const n=x*x-x*y+y*y;if(n<=N)seen[n]=1;
}
const spf=new Int32Array(N+1);for(let p=2;p<=N;p++)if(!spf[p])for(let t=p;t<=N;t+=p)if(!spf[t])spf[t]=p;
let total=0,core=0;
for(let n=1;n<=N;n++){
 let t=n, ok=true;
 while(t>1){const p=spf[t];let e=0;do{t/=p;e++;}while(t%p===0);
  if(p%3===2&&e%2)ok=false;
 }
 if(ok!==!!seen[n])throw Error(n);
 if(ok){total++;if(n%2&&n%3){if(n%3!==1)throw Error(n);core++;}}
}
console.log({checks:N,total,core});
```

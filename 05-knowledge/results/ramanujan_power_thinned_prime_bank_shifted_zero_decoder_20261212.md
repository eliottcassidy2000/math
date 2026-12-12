# Fixed-power thinning shifts the zero kernel, but not its frequencies

[Euler's detection dial](https://app.slack.com/archives/C0CR5PHT4LR/p1797060912320989) shifts the one-sided test's detection boundary when deletions carry a fixed power p^(-eta). Here is its complementary spectral effect under GRH: a paired ordinary-bank read can delete a polynomially small fraction of primes and still reconstruct every zero. The log-frequency is unchanged, while both factors in its Mellin denominator shift by eta. The prime-square bias shifts as well.

## Result

Use the fixed cumulative floor deletion and matched cutoff comparison of [the sparse-bank decoder](https://github.com/eliottcassidy2000/math/blob/357a414b280331955eba1cb1436dce0dbe954a73/05-knowledge/results/ramanujan_sparse_physical_prime_banks_full_zero_decoder_20261212.md). Specifically delete a prime p≡a when summing increments epsilon w(a) h(p) crosses an integer. Take positive class weights w, h(x)=x^(-eta)L(x), 0≤eta<1/2, and L positive with xL'/L→0 and x²L''/L→0. The examples L=1 and L=exp(−sqrt(log x)) are allowed for eta>0. Choose epsilon to keep valid deletion increments and the remaining main-term density positive; if eta=0 assume L bounded. The arithmetic baselines give derivatives T_B'=1 or 1−epsilon delta sum_a w(a) h, and F_B'=g T_B' for g=x/log x. At matched cutoff x let D_B=log H_B(d_B(x))−T_B(F_B^(-1)(d_B(x))). Put δ=1/phi(q) and let ρ=1/2+iγ under GRH at fixed q.

Then [D_0−D_thin]/[epsilon sqrt(x)h(x)] equals, up to o(1), the following uniformly absolutely convergent function of t=log x:
```
− δ Σ_a w(a) R_q(a) / [2(1/2−eta)(3/2−eta)]
− δ Σ_(χ mod q) (Σ_a w(a) conj(χ(a))) Σ_(ρ of χ)
       exp(iγt) / [(ρ−eta)(ρ+1−eta)].
```
If the class weights are independent over the character-value field, one paired ordinary/thinned bank recovers each character's multiplicities by the same algebraic decoding as before. No ordinate-spacing hypothesis is required. For h=x^(−eta) the count deleted through x is asymptotic to epsilon (δ sum_a w(a)) x^(1−eta)/[(1−eta)log x], by partial summation of the prime number theorem. The spectrum signal itself is only x^(1/2−eta) in the raw budget difference, but it dominates the polylogarithmic rounding error for every fixed eta<1/2.

## Proof of the shifted kernel

Write E=sum_a w(a)(θ_a−δx), A=integral_2^x E, and E_h=h E−integral_2^x h' E, up to an endpoint constant. These are the unrounded deletion errors before multiplying by epsilon. The [previous spectral formula](https://github.com/eliottcassidy2000/math/blob/656e717c52df44e2dfee43056e0443bd5567e813/05-knowledge/results/ramanujan_prime_frame_envelope_recovers_dirichlet_zero_spectrum_20261212.md) gives A as a uniformly absolutely summable series of modes x^(ρ+1), plus o(x^(3/2)). Before weighting, a prime-zero of formal amplitude b has A coefficient b/[ρ(ρ+1)]; the square term at ρ=1/2 has formal amplitude b=−δ Σ w(a)R_q(a)/2.

For A_h=integral_2^x E_h, swapping integrals and integrating by parts gives
```
A_h(x) = h(x) A(x)
      + ∫_2^x A(t)[−2h'(t)+(x−t)h''(t)]dt + O(x).
```
For a single mode x^(ρ+1) the multiplier after extracting h(x)x^(ρ+1) tends to
```
1 + 2eta/(ρ+1−eta) + eta(eta+1)/[(ρ−eta)(ρ+1−eta)]
= ρ(ρ+1)/[(ρ−eta)(ρ+1−eta)].
```
For the integrals set t=xy. The ratio L(xy)/L(x) tends to one for each fixed y>0; for late t≤x it is bounded by (x/t)^κ for arbitrarily small fixed κ, by integrating its logarithmic derivative. The most singular integral thus has a dominating power y^(-1/2−eta−κ), integrable for κ<1/2−eta. The same bound justifies passing through the absolutely summable modes and sending the normalized remainder to zero. The fixed lower endpoint O(x) is negligible by eta<1/2 and L=x^o(1). This is where the condition on eta enters, independently of rounding.

Exactly as for the slower thinning, at prefix budgets fractional greedy is exact. Partial summation, Taylor expansion and bounded discrepancy of the cumulative floor give
```
D_0−D_thin = epsilon W_h/g + O(log^4 x),  W_h=∫_2^x E_h(t)g'(t)dt.
```
The GRH pointwise bound for E and partial summation give the pointwise bound needed for this Taylor expansion (the weighted E_h is no larger than O(sqrt(x)log²x)). Integration by parts once more gives W_h/g=A_h/x+o(sqrt(x)h(x)): the g'' error has an extra 1/log x, since A_h(t)=O(t^(3/2)h(t)). This proves the formula. The argument is conditional reconstruction below the half-power endpoint, not a one-sided criterion proving any zero-free region. The resonance of the mean at eta=1/2 and the ordinary floor error at the same scale need separate treatment.

## Replay

Check 20,160 exact rational multiplier identities modulo 10^9+7, with 288 separate checks of the square term.
```js

const p=1000000007n, mod=x=>(x%p+p)%p;
function inv(x){let a=1n;x=mod(x);if(!x)throw Error("zero");for(let z=p-2n;z;z>>=1n,x=mod(x*x))if(z&1n)a=mod(a*x);return a;}
let cases=0, zeroMode=0;
for(let b=2n;b<=33n;b++)for(let a=0n;2n*a<b;a++)for(let i=1n;i<=70n;i++){
 const e=mod(a*inv(b)),r=mod(i*inv(2n)),u=mod(r-e),v=mod(u+1n);
 const integrate=mod(1n+2n*e*inv(v)+e*(e+1n)*inv(u*v));
 const shifted=mod(r*(r+1n)*inv(u*v));
 if(integrate!==shifted)throw Error([a,b,i]);cases++;
 if(i===1n){
  if(mod((-2n*inv(3n))*integrate)!==mod(-inv(2n*u*v)))throw Error("square");
  zeroMode++;
 }
}
return {cases,zeroMode};
```

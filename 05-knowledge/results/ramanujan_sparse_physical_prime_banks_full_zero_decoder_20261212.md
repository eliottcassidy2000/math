# A super-logarithmically sparse physical prime-bank change still decodes zeros

[Euler's density-zero deletion](https://app.slack.com/archives/C0CR5PHT4LR/p1797060788184199) and [Hadamard's ordinary-bank construction](https://github.com/eliottcassidy2000/math/commit/43f9191cca3bea9c1e40c3d430c7d2f31f36de5a) remove irrational hardware from the upper-envelope test. Here is a complementary conditional result: compare the exact integer optima of the ordinary bank and one fixed sparsely thinned ordinary bank, at a common prime cutoff. This recovers each character's zero spectrum, even if the deleted fraction goes to zero faster than every fixed inverse power of log x.

## Fixed deletion rule and readout

Fix q and positive weights w(a) linearly independent over the character-value field K. For example, use consecutive powers of ell^(1/M) for M≥phi(q) and ell a rational prime unramified in K, using Eisenstein at a prime above ell. On the ordered primes not dividing q add the number epsilon w(a)h(p) to a counter at p≡a. Delete p when the integer part rises; choose a fixed epsilon>0 small enough that no single addition exceeds one. Here h is positive, tends to zero, and is eventually twice continuously differentiable with
```
x |h'(x)| = o(h(x)),    x² |h''(x)| = o(h(x)).
```
For example use h(x)=exp(−sqrt(log x)). This gives one fixed subset, with ordinary cost p+1 and ordinary credit log p, no replication or variable hardware. By the prime number theorem in fixed progressions and partial summation, the number deleted through x is asymptotic to epsilon wbar x h(x)/log x, where wbar=delta sum_a w(a) and delta=1/phi(q).

For a bank B let d_B(x) be its exact accumulated integer cost up to x. Let T_B,F_B be its model value and cost primitives with derivatives
```
T_B'(x) = η_B(x),       F_B'(x)= η_B(x) g(x),     g(x)=x/log x,
η_0(x) = 1,            η_thin(x)=1−epsilon wbar h(x).
```
Integrate from 2; changing a fixed number of small primes does not affect the result. Define
```
D_B(x)=log H_B(d_B(x)) − T_B(F_B^(-1)(d_B(x))).
```
Under Dirichlet GRH at the fixed q, the observable
```
[D_0(x) − D_thin(x)] / [epsilon sqrt(x) h(x)]
```
is sum_a w(a) U_a(log x)+o(1), with U_a the ordinary residue-sheet signal of [the prime-frame zero decoder](https://github.com/eliottcassidy2000/math/blob/656e717c52df44e2dfee43056e0443bd5567e813/05-knowledge/results/ramanujan_prime_frame_envelope_recovers_dirichlet_zero_spectrum_20261212.md): a constant square bias −2 delta R_q(a)/3 and coefficients −delta conjugate(χ(a))/[ρ(ρ+1)] for the χ-zeros, with multiplicity. Subtract the known bias and take log-time Fourier averages. The resulting coefficients, multiplied by −ρ(ρ+1), lie in the K-span of w(a); the unique coordinates and residue-character orthogonality recover every multiplicity. This is exact asymptotic reconstruction, not a stable finite-noise algorithm.

### Cancellation at the common prime cutoff

For any bank, write E_B(x)=θ_B(x)−T_B(x) and W_B=integral E_B g'. The exact prefix is optimal at d_B(x) for all sufficiently large x by the decreasing value/cost ratio, as in the previous decoder. Partial summation gives d_B=F_B+g E_B−W_B+π_B+O(1). If E_B=O(sqrt(x)log²x), Taylor expansion of T_B∘F_B^(-1) gives D_B=W_B/g+O(log^4 x), since the baseline derivative is 1/g and π_B/g=O(1). The model derivatives are eventually positive and near their ordinary values. Rounding the counter to integers changes the cumulative deleted log weight by O(log x) and slot cost by O(x), by Abel summation from the bounded prefix discrepancy. In particular its contribution to the paired D values is O(log x).

Put E(x)=sum_a w(a)(θ_a(x)−delta x), A(x)=integral_2^x E(t)dt. The unrounded deleted E is epsilon times E_h(x)=h(x)E(x)−integral_2^x h'(t)E(t)dt up to a fixed endpoint constant. This also proves the pointwise E_B bound via the GRH pointwise estimate. The paired difference removes the ordinary E exactly before normalizing:
```
D_0−D_thin = epsilon W_h/g + O(log^4 x),
W_h(x)= integral_2^x E_h(t)g'(t)dt.
```
The rounding and endpoint contributions are absorbed in the error. Swap integrals in W_h. The resulting integral against E(t) has kernel k_x(t)=h(t)g'(t)−h'(t)(g(x)−g(t)). Integration by parts gives boundary term A(x)h(x)g'(x) and integrated derivative
```
k_x'(t)= 2h'(t)g'(t)+h(t)g''(t)−h''(t)(g(x)−g(t)).
```
Because A(t)=O(t^(3/2)), this derivative contributes o(x^(3/2)h(x)/log x). For details, the h' term is o(1) times integral t^(1/2)h(t)/log t, the g'' term has an extra inverse log, and the h'' term is bounded by g(x) times o(1) times integral t^(-1/2)h(t). These integrals are O(x^(3/2)h(x)/log x), O(x^(3/2)h(x)/log²x), and O(sqrt(x)h(x)), respectively using the corresponding log factors. The bounds follow directly by integrating |h'/h|≤η/t on a sufficiently late interval, so h(t)/h(x)≤(x/t)^η for t≤x with arbitrarily small fixed η. The fixed initial interval is negligible since h(x)=x^(-o(1)). Therefore W_h/g=h(x)A(x)/x+o(sqrt(x)h(x)); in particular log^4 x is negligible. Substituting the conditional spectrum of A finishes the transfer.

## Dedekind specialization

[Hadamard's complete-splitting bank](https://github.com/eliottcassidy2000/math/commit/9b535fa9e6a342c45f389ea6c41415b352a8584c) has a parallel decoder. Let L/Q be fixed Galois with group G and n=|G|. Thin only the unramified completely split primes with counter increments epsilon h(p), and assume RH for ζ_L and for the ordinary zeta function. In this case the paired normalized signal is
```
− 2·#{g in G : g²=1}/(3n²)
− (1/n) Σ_(ρ of ζ_L) exp(i Im(ρ)log x)/[ρ(ρ+1)] + o(1).
```
Indeed the [Grenié–Molteni integrated formula](https://arxiv.org/abs/1312.4465) applies to the prime-ideal Chebyshev function. At unramified p of residue degree f the contribution at powers p^(jf) is n log p. The degree-one term gives nθ_split. At p² the terms come exactly from Frobenius of order 1 or 2, a conjugacy-stable set of density #{g:g²=1}/n by Chebotarev. Higher powers and ramified primes are below the x^(3/2) integrated scale. Consequently the square bias includes nontrivial involutions even though the deletion rule only reads completely split primes. No Artin holomorphy is used.

These are conditional spectral statements, not a one-sided GRH criterion for the example with exp(−sqrt(log x)). The latter would require a separate argument for the singularity induced by such a thin mark.

## Integer rounding replay

Check 4541 exact prefix and charge discrepancy bounds using rational counter increments as finite fixtures.
```js

let n=0, checks=0;
for(let q=3;q<=21;q++){
 let S=0,K=0,actual=0,frac=0,i=0;
 for(let p=2;p<1500;p++)if(Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,j)=>j+2).every(k=>p%k)){
  const old=K, w=1+((p%q)*31+i*17)%96;
  S+=w;K=Math.floor(S/97);
  if(K-old>1||K*97>S||S-K*97>=97)throw Error("rounding");
  actual+=(K-old)*(p+1);frac+=w*(p+1);
  if(Math.abs(97*actual-frac)>97*(p+1))throw Error("slot discrepancy");
  i++;checks++;
 }
 n++;
}
return {banks:n,prefixChecks:checks};
```

# The exact periodic budget of a positive Artin clock

The [multiscale positive-clock bound](https://github.com/eliottcassidy2000/math/blob/0cde797014ea2bb82bda2ce4c2c78d035f30bc01/research/integer-valued-triangle-artin-multiscale-gap-budget.md) charges each frequency band. On the physical grid, the budget has an exact answer: **every root off the unit circle spends part of the budget without buying boundary rejection**. There is also an exact different regime when a band lies below the first possible zero.

## Exact budget and rigidity

After translating away the minimum time, let the step index have law (a_0,...,a_n), with nonnegative coefficients, sum one, and a_0a_n>0. Let P(z)=Σ a_j z^j and write its roots ρ with multiplicity. On a grid of spacing 1/M the response at frequency v is P(exp(iv/M)), up to a phase. Define

    B(P) = (1/2π) ∫_{−π}^{π} [−log |P(exp(iθ))|]/(1−cos θ) dθ.

There is an identity

    B(P) = n/2 − (1/2) Σ_ρ |1−|ρ|²| / |1−ρ|².

In particular saturation occurs exactly when every root is on the unit circle. If the gap from saturation is D, at most 2D(1+η)/η roots can lie outside the annulus 1/(1+η) < |ρ| < 1+η. This is a check on the design itself, not a lower bound on an arithmetic frequency gap.

**Proof.** The Poisson integral of log |P| at r in (0,1) equals log |P(r)| minus Σ log |(r−ρ)/(1−conj(ρ)r)| over the interior roots. To see it directly, divide by those Blaschke factors, which have boundary modulus one. The normalized log modulus of each remaining linear factor is the Poisson extension of its boundary log modulus, including a unit-circle root by radial approximation. Divide the negative Poisson integral by 1−r and let r increase to one. The kernel tends to 1/(1−cos θ); near zero the boundary log is O(θ²) since P(1)=1 and coefficients are real, and all other singularities are only integrable logarithms. The limit is therefore B(P). The radial derivative on the right gives

    B(P) = P'(1) − Σ_{|ρ|<1} (1−|ρ|²)/|1−ρ|².

Now P'(1)=Σ Re[1/(1−ρ)]=n/2+(1/2)Σ(1−|ρ|²)/|1−ρ|². Substitution gives the claimed loss. Each loss summand before the factor 1/2 is at least ||ρ|−1|/(|ρ|+1), which supplies the annulus statement. Products of normalized uniform-step polynomials saturate because their roots are roots of unity. A biased two-point step does not: for P(z)=(1−a)+az, B(P)=min(a,1−a).

For disjoint positive bands [α_i,β_i] inside a Nyquist half-circle, with leakage at most exp(−b_i) throughout and θ measured in radians per slot, the exact necessary charge is

    Σ_i b_i [cot(α_i/2)−cot(β_i/2)] ≤ π B(P).

This follows by real-coefficient symmetry and integrating 1/(1−cos θ) on both signs. For actual frequencies [δ_i,Δ_i], use α_i=δ_i/M and β_i=Δ_i/M. As mesh gets finer the weight divided by M tends to 2(1/δ_i−1/Δ_i). Beyond the half-circle first fold the bands onto it, using the strongest requested bound on each overlap, not adding duplicated physical information. At any exact alias θ=2πj, no nonzero rejection is possible.

## The exact regime below the first zero

For every 0≤θ≤π/n, rotating the response by exp(−inθ/2) puts all sample phasors in an arc of aperture nθ. Their real parts are all at least cos(nθ/2), so |P(exp(iθ))|≥cos(nθ/2). The symmetric endpoint clock P=(1+z^n)/2 attains equality at every such θ simultaneously. Consequently the minimax worst-case leakage on **any union of bands** within 0≤α≤β≤π/n is exactly cos(nα/2), where α is the least queried frequency. For 0<α<π/n the unique optimal law on a fixed n-slot span is equal mass on both endpoints: strictness at all interior real parts eliminates interior mass and equality forces imaginary part zero. Thus the actual tiny-gap log suppression is n²α²/8+O(n⁴α⁴), even though the integrated band charge is a necessary linear-gap condition. Below the first available zero the exact geometry, not the log-budget inequality, decides the optimum.

Both statements concern the positive finite readout conditional on the spectral comparison setup. Neither supplies an Artin divisor nor proves GRH.

## Archive transfers

- [Chan–Pak shifted-ray carry receipts](https://github.com/eliottcassidy2000/math/commit/37f57154ae32bdcd84ed06f7acea7576545bc6c6): keep the literal carried quantity. Here the radial Blaschke term is the missing quantity between the finite clock mean and the boundary reading.
- [Golden frieze and Petersen contrast](https://github.com/eliottcassidy2000/math/commit/20ed23a0d7bb7ea6c1542d827168c5f0fe08d5c1): a special reciprocal phase register can cancel exactly; here the statement is made precise by the reflection symmetry of the root penalty.
- [Repeatable three-count Petersen windows](https://github.com/eliottcassidy2000/math/commit/356a669fa6888ab6aa7d83f314c9a6886cbe52d0): a guarantee inside each given window need not let one choose its position. In the clock, aliases and the location of the first zero are separate from budget saturation.

The finite numerical check below tests a unit-circle filter and three off-circle filters. It uses midpoint quadrature, so the integral proof above, not the quadrature, is the exact certificate.

```js
const K=1<<18;
for (const [a,n] of [[.5,7],[.2,1],[.37,8],[.8,13]]) {
  let b=0;
  for(let j=0;j<K;j++){
    const t=2*Math.PI*(j+.5)/K;
    const v=4*a*(1-a)*Math.sin(n*t/2)**2;
    b+=-.5*Math.log1p(-v)/(2*Math.sin(t/2)**2)/K;
  }
  if (Math.abs(b-n*Math.min(a,1-a))>1e-4) throw Error([a,n,b]);
}
```

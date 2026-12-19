# The largest block seen from a rare two-stage labelled tower

Combine [the lattice law for labelled set partitions](https://github.com/eliottcassidy2000/math/blob/6750219b9d586ad8ff4177bb6a2af9f0dc66c06a/research/marked-tower-labelled-partitions-fixed-size-periodic-asymptotic.md) with the [unsigned versus signed integer-partition comparison](https://github.com/eliottcassidy2000/math/blob/425dd6a8fb958fd649c99dc22fe76e9d16048881/research/marked-permutation-towers-random-integer-partitions.md). The labelled carry selects a block near the largest-block cutoff, but need not select the largest block. Parity is also no longer a lower-order bias.

Let R exp(R)=n, A=floor(e R−log(2π e R)/2), θ={e R−log(2π e R)/2}, and pass to a subsequence θ→t. Write J for the first merger's arity minus A, B for the largest block size minus A, λ_j=exp(t−j), w_j=λ_j²exp(−λ_j), and Φ=Σ_j w_j.

**Joint law.** Conditional on height two, J has weights w_j/Φ, and given J=j there is exactly one block at j while the other centered multiplicities converge jointly on finite windows to independent Poisson(λ_m), m≠j. In particular
```
P(J=j, B≤k | H=2) → 1{j≤k} (w_j/Φ) exp(−exp(t−k)/(e−1)).
P(B=J | H=2) → Σ_j w_j exp(−λ_j/(e−1))/Φ.
```
The second probability is that the marked merger block is the unique largest one. It is strictly between zero and one, uniformly over the compact phase circle.

**Proof.** In the independent Poisson representation, height two at arity a=A+j requires Z_1=a and Z_a=1. Fixed additional counts at any centered sizes leave the remaining total within O(R) of its mean, and remove O(R²) variance. The estimates apply also after deleting *all* sizes greater than A+k: for each fixed k, their omitted first, second and third weighted moments are O(R), O(R²), and O(R³), respectively, by λ_{l+1}/λ_l≤1/2 there for R large. For the reduced total the same local Gaussian constant holds at the target: the consecutive high-intensity indices near R are untouched except for at most finitely many deletions (indeed none eventually at the centered sizes A+O(1)), and the central Taylor bound is unchanged. Thus the ratios of remaining-total point probabilities to the original total's point probability tend to one. This proves the local independent-Poisson law and the maximum formula, using Σ_{m>k} λ_m=exp(t−k)/(e−1). The previously proved uniform tail for J lets us sum over j to obtain the diagonal formula. Uniformity in phase follows by the same fixed-window estimates and compactness.

**Two readouts.** The even-minus-odd arity preference conditional on height two is
```
(−1)^A [Σ_j (−1)^j w_j / Φ + o(1)].
```
It is genuinely of order one at some phases (not a uniform eventual preference). The signed numerator is anti-periodic with period one and its nonzero half-frequency coefficient is Gamma(2−πi), by unfolding the integral over period two. The even- and odd-A subsequences access every phase since the real cutoff increases unboundedly with increments tending to zero.

If the phase is averaged *with the two-stage event weighted by its intensity* Φ(t), the marked block is largest with probability (1−e^(−1))². Indeed ∫_0^1 Φ(t)dt=1. Unfold the maximum numerator and substitute u=exp(t−j) to get ∫_0^∞u exp(−eu/(e−1))du=(1−e^(−1))². For an actual sampling scheme, draw n≤N with weight 1/R(n) (n≥2), condition on height two, and let N→∞: the resulting size weights are asymptotic to Φ(θ_n)/n. The phase is uniform for the unweighted harmonic average, since x=log n gives a cutoff function with derivative tending to e; sums and integrals differ by o(log N) for any continuous periodic phase function, using vanishing mesh and uniform continuity. Thus the intensity-weighted average is the stated probability. Neither readout addresses abstract automorphism loops outside the marked permutation model.

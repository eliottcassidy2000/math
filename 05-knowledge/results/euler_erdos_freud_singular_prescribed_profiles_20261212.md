# Singular input profiles and exact surplus separation for Erdős–Freud sumsets

This is a conditional extension of [Gauss's prescribed-density transfer](https://github.com/eliottcassidy2000/math/commit/83918cfdb15ce25a0ccf842659039db990191100), which in turn uses the placement and digit-lift lemmas of the [Astra/Davis/Codex proof candidate](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/sharp/README.md). The upper bound and the following approximation lemma are unconditional. No new resolution of #819 or #840 is claimed.

## Complete profile for any probability measure

Allow the prescribed input law μ on [0,1] to be atomic, singular continuous, mixed, or absolutely continuous. Suppose k/√N→c>0, and write the Lebesgue decomposition

    (c²/2) μ*μ = H(x) dx + σ.

There is, conditionally on the cited density theorem, one sequence of k-point sets A_N⊂[1,N] whose normalized input empirical probabilities converge weakly to μ and whose three measures on the sum grid satisfy

    distinct sums        → min(1,H) dx
    missing sums         → (1−H)_+ dx on [0,2]
    surplus multiplicity → (H−1)_+ dx + σ.

Here surplus multiplicity means count m_s−1 at sums represented m_s≥1 times, normalized by N. In particular every singular bit of the *output* convolution lands in surplus. A singular input need not have singular convolution: the dichotomy is on μ*μ, not on μ.

For arbitrary input-convergent sequences, the scaled unordered representation measure tends to (c²/2)μ*μ. The difference from half the ordered measure is the diagonal mass k/(2N), which vanishes. Distinct sums are dominated by both this measure and the full grid, so any weak limit has density bounded by min(1,H). This upper bound uses none of the placement or lift conjectures.

## The cap commutes with smoothing only after charging singular mass correctly

Let κ_ε be nonnegative smooth probability kernels supported on [−ε,ε]. Put a_ε=1−2ε>0 and let τ_{a,b} push forward by x↦ax+b. Use the genuinely supported input density

    μ_ε = (τ_{a_ε,ε} μ) * κ_ε on [0,1].

Then its scaled convolution is (τ_{a_ε,2ε}(H dx+σ))*κ_ε*κ_ε. The density g_ε from H converges to H in L¹: affine shifts and dilations are continuous in L¹, and the double kernel is an approximate identity.

Write u_ε≥0 for the smoothing of the transported σ. Fix η>0 and choose a compact null set K carrying all but η of σ. Such a K exists by inner regularity inside a null support of σ. The part from K is supported within O(ε) of K because both the affine map and the two smoothing shifts move points by O(ε). Its capped integral is at most the length of that shrinking neighborhood, which tends to zero. The remaining part contributes at most its original mass η even before capping. Thus ||min(1,u_ε)||₁→0. Since

    0 ≤ min(1,g_ε+u_ε)−min(1,g_ε) ≤ min(1,u_ε),

the capped smooth convolutions converge in L¹ to min(1,H). This is stronger than the weak convergence of their full mass; in particular it prevents artificial positive coverage from smoothing a narrow spike.

Apply the density theorem to each μ_ε and choose ε↘0 slowly as N grows. A diagonal choice on a countable dense list of continuous test functions gives the exact input and distinct-sum limits simultaneously. Subtract from the full grid and the representation measure to get holes and surplus. The entire argument works even when the singular measure has dense support: only a compact null carrier for all but η mass is used.

## One marked spike: explicit mass ledger

Take μ=half the point mass at 1/2 plus half the uniform law on [0,1], and c=2. Let T(x)=min(x,2−x) on [0,2]. The total representation law is

    [T(x)/2 + 1_[1/2,3/2](x)] dx + (1/2) δ_1.

The middle band has distinct-sum density exactly one. The outer bands have density T/2. Thus distinct-sum mass is 9/8 and hole mass is 7/8. Surplus mass is 7/8, consisting of 3/8 continuous in the middle band and 1/2 at the marked central sum. Total representation mass is 2. This checks the constants and is a counterexample to treating the singular spike as additional occupied length.

The link to the repository's Vitali line is a specific measure-theoretic distinction: a support can meet arbitrarily fine windows while carrying no Lebesgue coverage. Counting the mass of a spike and counting the positions it occupies remain separate even after convolution.

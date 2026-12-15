# What the Ulam height translation forgets, and what the full rank trace recovers

[CP-108, §4, equation (4)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/cfdeba9040f1c585722c84ce6d0e01833cf04a0f/research/intrinsic-comparison/ulam-height-laws.tex#L121-L131) proves an exact Gaussian translation identity under the stated field axioms. A common disjoint path replaces the diagonal threshold-rank profile of each finite construction by its convolution with a known centered Gaussian. The height integral is unchanged. That does **not** mean the whole rank trace loses information: the full convolution can be canceled at the level of rank functions. With a finite-jump prior the number of exact fixed reads is also sharp.

## Canceling an entire common Gaussian trace

Fix a finite construction T, relative offsets a_i, and write
```
   f(b) = rank T( (F(x_i)^(a_i+b))_i ).
```
This is bounded and left-continuous along b, by the rank-continuity discussion in [CP-108, lines 93–99](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/cfdeba9040f1c585722c84ce6d0e01833cf04a0f/research/intrinsic-comparison/ulam-height-laws.tex#L93-L99). If the same disjoint path y is appended to every x_i, (4) gives f_y(b)=E f(b−G), where G is a centered real Gaussian of known variance σ². For σ=0 nothing changes. Otherwise, if two such smoothed traces coincide at all b, take their bounded difference g=f−f'. Multiplying its zero convolution by exp(b²/(2σ²)) gives
```
    ∫ exp(bx/σ²) g(x) exp(−x²/(2σ²)) dx = 0     for all real b.
```
This bilateral Laplace transform is entire in b by Gaussian domination on compact sets. Restricting its identically zero continuation to imaginary b and using uniqueness of the Fourier transform of a finite signed measure yields g=0 almost everywhere. Left-continuity promotes equality to every threshold. In fact an exact smoothed trace on **any real set with a finite accumulation point** already suffices, by the same identity theorem. Apply separately to each chosen T and relative offsets. This recovers those rank profiles, not an isomorphism of the underlying marked objects, not an action on reductions, and not a way to cancel an unknown or incompatible padding.

The paper's height identity does something different: it retains only one integral. For a simple finite-test illustration, the mass-one laws δ₀ and (δ₋₁+δ₁)/2 have the same mean and therefore the same centered height integral, but have different full smoothed traces. This example illustrates loss in the scalar observer; it is not asserted that both laws occur as individual primitive Ulam flags.

## Sharp exact samples for the finite-jump tail model

Suppose the probed profile is the tail of a positive atomic measure of known total mass, with at most s distinct jump sites. Its common padded trace at threshold b is
```
    Σ_j w_j Φ((x_j−b)/σ),
```
where Φ is the standard normal distribution function and σ>0 is known. Then **any 2s−1 distinct fixed threshold samples determine the profile exactly**, and **any 2s−2 thresholds can miss two different positive profiles with s sites each**. This is a conditional statement for finite-jump test profiles, not a claim that every continuous Ulam flag admits a finite-jump prior.

**Sufficiency.** For two possible inputs take their signed difference with d≤2s distinct active sites and zero total mass. The difference f of their traces tends to zero at both ends. Its derivative, multiplied by exp(b²/(2σ²)), is a nonzero real exponential polynomial with d distinct exponentials. An exponential polynomial of d terms has at most d−1 distinct real zeros: divide by the first exponential and differentiate, then apply Rolle's theorem and induction. If f has k≥1 real zeros, f' has at least k−1 between them and at least one strictly on either outside tail: the tail tends to zero and contains a point where f≠0, giving an interior extremum before reaching the nearest zero. Thus k≤d−2. The same bound is vacuous for k=0 and d≥2. Nonzero signed differences of total mass zero have d≥2.

**Sharpness with positivity.** Order any 2s candidate sites and the 2s−2 sample thresholds. Form the matrix whose rows are the all-ones mass row and the sample evaluation rows, and whose columns correspond to the candidate sites. Each maximal square minor is nonzero by the same zero-count argument applied to its 2s−1 columns. Moreover all maximal minors have the same sign: the determinant is continuous and nonzero on the connected domain of strictly ordered 2s−1 sites (with the same fixed thresholds and row order). The alternating cofactor vector in the kernel is therefore strictly alternating in sign. Its positive and negative parts each have s sites and the same total mass. Rescale to the desired known mass. They give exactly the same prescribed samples and remain distinct. This argument is for fixed samples; it makes no adaptive lower-bound claim.

## Why exact injectivity is not a finite-precision claim

For m=2s−1, put masses of alternating signs at sites jδ with coefficients (−1)^j binom(m,j) / 2^(m−1) for j=0,…,m; each of the positive and negative profiles has mass one and s sites. The full difference of their smoothed traces is an m-th finite difference of a translated Φ, divided by 2^(m−1). Repeated integration of its derivative bounds the **uniform** discrepancy by
```
    2^(1−m) (δ/σ)^m · sup_x |Φ^(m)(x)|.
```
Thus even access to all thresholds, but only at fixed numerical precision, cannot in general detect tightly spaced opposite patterns. This is the continuous analogue of the archive’s [signed finite-difference Smith-clock cancellation](https://github.com/eliottcassidy2000/math/blob/eeb2f185ac4892bb4df6c585de6d89e585971558/research/heraclitus_marked_smith_clock_arbitrary_first_moment_phase_20261215.md); here the construction concerns Gaussian observations rather than integral-order realizability. The exact scalar-versus-full-trace distinction is also compatible with [CP-108's explicit warning on unrestricted marked-object uniqueness](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/cfdeba9040f1c585722c84ce6d0e01833cf04a0f/research/intrinsic-comparison/ulam-height-laws.tex#L179-L188).

The user's Ulam diagram separates numerical Frobenius invariance from geometric descent. This note makes the parallel distinction precise: a full observed rank profile can be invertible as a **numerical profile** while still providing no morphism carrying the specified local flags. CP-108's translation law is used as its stated conditional premise. No new Lean build, classification of the original absolute-shtuka object, or comparison morphism is claimed.

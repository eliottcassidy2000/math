# A sharp precision cutoff for growing-wheel endpoints, with the wheel column retained

Start from the [dyadic endpoint coupling](https://github.com/eliottcassidy2000/abstract-structures/commit/6832135bc9e10a5c04fb2c796004bcad8b0f90c8) and the [conditional endpoint estimates](https://github.com/eliottcassidy2000/math/commit/75d1c0d780589edfc9aef2360454bd7b4fe2f9f6) for the [Perez Ibarra–Flores Rodriguez growing-wheel model](https://arxiv.org/html/2612.17568v1). The next-order precision threshold depends on whether one retains the ordinary wheel class. The statements below concern endpoint reads under independent retention, not higher bits of the folded apex or actual primes.

## Exponent above one half is impossible, even without the wheel mark

Condition as in the dyadic endpoint comparison and seek n further successes. Except for probability exp(−Ω(log² n)), the endpoint lies where its conditional expected rank is within sqrt(n) log n of target. The survivor and retention estimates imply the associated physical interval has length n^(1/2+o(1)): q is n^(−o(1)), and crossing a partial wheel incurs at most n^o(1) additional sites. Equivalently use the same central range proof as for the positive uniformity result. Reducing this range modulo 2^k gives at most n^(1/2+o(1)) odd words. If k≥(1/2+δ)log₂ n, for fixed δ>0, uniform on the odd residues assigns that support o(1) probability, whereas the endpoint assigns it 1−o(1). Hence TV tends to one. At the dyadic epochs the upper bound for matching any coupling to a fresh conditionally uniform residue is summable (at most the uniform share of the range plus the omitted Gaussian tail and exceptional past probability). Borel–Cantelli shows in particular that a coupling cannot agree eventually in this regime. Together with the published subcritical coupling this makes the exponent 1/2 sharp.

## Inside a single block: the marked critical profile is a wrapped normal

Given the exposed history, let x_* be an integer where the conditional expected rank crosses n−1 and V_* the corresponding count variance. Write Q for the squarefree block modulus, d=φ(Q); x_* is of order n log n and V_* is of order n under the same typical-start hypotheses. For this local profile assume the entire central region |μ(x)−(n−1)|≤√n log n, with an extra wheel period on both ends, lies in one block. Do not infer that interior condition at every dyadic epoch.

Define Σ=√V_* log x_* as the physical endpoint fluctuation scale. Keep the ordinary residue a=x mod Q as a mark, where a ranges over the d reduced classes. In that class use the integer coordinate v=(x−a)/Q. For k≥1 put M=2^(k−1); because Q is twice an odd number, the map from v mod M to x mod 2^k is bijective for each a. Let λ=M Q/Σ. Compare the joint law of the mark and the low word to uniform on the d×M pairs. Along sequences where interior holds and λ→λ_0∈(0,∞), the limiting total variation is
```
    (1/2) ∫_0^1 | ∑_(j∈Z) λ_0 φ(λ_0(t+j)) − 1 | dt,
```
where φ is the standard Gaussian density. For λ→0 the limit is zero; for λ→∞ it is one. Thus retaining the wheel class moves the refined scale to M≈Σ/Q, not simply M≈Σ, though the exponent in n is unchanged. Removing the mark can only reduce TV; no unmarked critical profile is asserted.

### Local limit with the correct scale

The probability at a survivor x is q(x) times the probability that its independent past fresh-count sum equals n−1. Write μ,V for that sum's mean and variance. The elementary Poisson-binomial local bound uniformly in integer k is
```
 P(count=k) = V^(-1/2) φ((k−μ)/√V) + O(V^(-1)).
```
For completeness: center each Bernoulli factor. The logarithm of the characteristic product is −Vt²/2+O(V|t|³) for small t by Taylor expansion and the bounded third absolute moments. On |t|≤V^(−2/5) compare the product to exp(−Vt²/2), integrate O(V|t|³ exp(−cVt²)) to get O(V^(-1)), and use exp(−2V sin²(t/2)) elsewhere. Fourier inversion yields the stated bound.

Within the central band, V−V_*=O(√n log n) and q(x)=Q/[d log x]. Complete wheel cycles contribute expected count Q/log x to leading order, and at the two incomplete cycles the possible error in count is O(Q/log x_*). Hence uniformly for |x−x_*|=O(Σ log n),
```
 μ(x)−(n−1) = (x−x_*)/log x_*
       + O(1+Q/log x_* + |x−x_*|²/(x_* log² x_*)).
```
One may derive this directly by using the constant rate 1/log x_* on complete cycles and bounding the total change of 1/log x on the interval; the rank-crossing overshoot is at most one. These errors divided by √n are n^(−1/2+o(1)). Summing the local limit errors weighted by q(x) over the central band costs O(log n/√n); varying V and q and replacing the Gaussian argument costs n^(−1/2+o(1)). The mass outside is negligible. Therefore the joint distribution on (a,v) is within o(1) in total variation of the discretized Gaussian weights
```
       (1/d) (Q/Σ) φ((a+Qv−x_*)/Σ).
```
The weights sum to 1+o(1) since Σ/Q→∞; one may normalize them.

### Wrap and compare

On the v-scale each wheel class has standard deviation Σ/Q→∞. Reduce v mod M and sum the Gaussian weights along a residue progression. For λ bounded away from 0 and ∞ this is a periodic wrapped Gaussian sampled on the M-point grid, with a translation depending on (x_*−a)/Q. The Riemann sum for its TV from uniform converges uniformly over translations, giving the displayed integral. For λ→0 the small-step Gaussian Riemann sum tends to uniform uniformly in its shift (a bounded-variation Riemann sum also suffices); for λ→∞ the Gaussian puts 1−o(1) of its mass on o(M) residues. Because the comparison is joint with a, the bijection to the actual low word preserves TV, including the nontrivial affine residue permutation. This last step is why it would be incorrect to claim the same critical profile after just discarding the wheel mark.

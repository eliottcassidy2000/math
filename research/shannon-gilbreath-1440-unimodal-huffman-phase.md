# Huffman rounding for any diffuse unimodal triangle-count prior

This combines [Hadamard's weighted optimal coloring](https://github.com/eliottcassidy2000/math/blob/95b0322eb391810090460d29e276b132fa688f5f/research/hadamard-gilbreath-1440-joint-erasure-optimal-average.md), [Euler's clipped geometric picture](https://github.com/eliottcassidy2000/math/blob/9e95c1c77e18eb7b8b39f21844924c573eb39bce/research/gilbreath-joint-erasure-framing-quantitative-unimodal.md), and [the binary rounding argument](https://github.com/eliottcassidy2000/math/blob/21060c02f3e269895d63a79f2f3273ddda641f85/research/shannon-gilbreath-1440-huffman-rounding-constant.md).

In the weighted model assign arbitrary probability to product cliques, uniform within each clique. Let T count triangle coordinates, and let p_t=P(T=t). Suppose p is unimodal and its largest atom q tends to zero, with no independence assumption. The exact optimal prefix mean is
```
m + E[T] log2(3/2) + H(T)
  - (3 log2(3)-2) + log2(1/ln 2) - 1/2 + o(1).
```
The only new step is to show fractional information uniform for this much larger class of sources. The entropy term follows from Euler's quantitative geometric bound.

Let B be the minimum count compatible with the nested label J, and let s_b=P(B=b). For b>=1 the probabilities s_b equal those of T-L, with L independent geometric P(L=r)=(1/3)(2/3)^r. The b-th shell has q_b/3 equally probable labels, q_b=2^m(3/2)^b. Its information is I_b=log2(q_b/3)-log2(s_b). The b=0 shell carries at most 3q, because s_0=P(T<=L)<=sum_t q(2/3)^t. Omit any zero-mass shells.

Extend p and the law of T-L by zero outside their supports. The total variation in the sequence sense (sum of absolute consecutive differences) of p is 2q. Convolving with the geometric probability does not increase it. Restrict to b>=1 and extend by zero again, adding at most q at the cut, so the variation of s on that range is at most 3q.

At nonzero integer Fourier frequency k the contribution from b>=1 is, up to a unit scalar,
```
sum_{b>=1} exp(2 pi i k b log2(3/2)) * s_b^(1 - 2 pi i k / ln 2).
```
The map x -> x^(1-it), extended by 0 at zero, is Lipschitz on the nonnegative reals with constant sqrt(1+t^2), by integrating the derivative of constant modulus. Hence the coefficient sequence above has variation O((1+|k|)q). Multiplying the sum by 1-exp(2 pi i k log2(3/2)) and shifting indices bounds it by this variation. The denominator is nonzero for each k. With the clipped shell included the Fourier coefficient is O_k(q). Weyl gives uniform fractional information; the Kraft multiplier proof applies unchanged. This avoids a local limit theorem, separate control on consecutive ratios, and any need for binomial concentration. It also explains what would have to be checked in a different base: the rotation has to be irrational in that base.

As an explicit non-binomial test, take T uniform on {0,...,m}. It can come from fully nested triangle positions rather than independent ones. The formula becomes m(1+(1/2)log2(3/2))+log2(m+1)-(3 log2(3)-2)+log2(1/ln 2)-1/2+o(1). The overhead is now a full log despite exactly the same rounding constant. No distribution of consecutive primes is posited.

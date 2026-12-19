# The first packet that detects a Markov cooling bias

Use the [signed-offset packet laws for stationary strictly positive binary Markov chains](https://github.com/eliottcassidy2000/math/blob/304e4fb12f12a0fb2b7b33910a2f54bdfc0c7e39/research/gilbreath-markov-cooling-negative-correlation-packet-limits.md) and [Hardy's negative-correlation example](https://github.com/eliottcassidy2000/math/blob/d8fb3fcf42c2c065b4a082287f6765922359d411/research/hardy-gilbreath-markov-endpoint-cooling-shifted-carry.md). Let μ be the stationary mean in spin coordinates ±1 and λ the second transition eigenvalue. Exclude the iid fair chain (μ=λ=0). The following compares a limiting packet with independent fair bits, not parameter recovery within the nonfair family.

- For every **nonnegative offset** v, at most **two outputs** distinguish its limiting law from fair. The pair can be tested through two named moments: the first bit and the XOR of the first two bits. If v>0 is even the first bit alone always suffices. For odd v, two can really be necessary (Hardy's tuned example). At v=0 the first bit suffices exactly when μ≠0.
- For a **negative offset** −d, the shortest detecting window is exactly **d+1** if μ≠0 and **d+2** if μ=0 (necessarily λ≠0 here). Neither length depends on the surviving high weight.

## Why these windows work

For selected Markov spins at i₁<⋯<i_k with last gap ℓ, the joint moment obeys

    m_k = μ(1−λ^ℓ)m_(k−1) + λ^ℓ m_(k−2).

This is conditional expectation at the previous selected index, using that the preceding spin squared is 1. Flip all spin labels beforehand if needed so μ≥0. On an even-spaced support, all coefficients in the recursion are nonnegative; the moment is strictly positive if μ>0, and for even k it is strictly positive also when μ=0 and λ≠0.

The first selected output of a nonnegative offset v gives the chain moment on the support of (1+X)^v, raised to the surviving positive even copy count. The XOR of the first two outputs instead tests (1+X)^(v+1). For v>0 one of v,v+1 is strictly positive and even. Its support is even-spaced and it has even size (evaluate the polynomial at X=1). The preceding positivity gives a nonzero witness regardless of the sign of λ. At v=0 the two candidate moments before the even copy power are μ and μ²+(1−μ²)λ, so if the first vanishes the second is λ≠0.

For symmetric chains (μ=0), Hardy’s shift identifies the input's first differences with iid flip bits, so the corresponding iid depth is t−1. An unshifted deficit d becomes an iid deficit d+1, with the same high copy count, consistent with the detector count below.

For a deficit d, its first d output spins are independent fair bits, and independent of the filtered register. At length d+1 there is one difference-register bit, whose spin mean is μ raised to the even copy count. If μ=0 this register bit is fair, so the entire d+1 packet is still fair by the invertible Pascal change of coordinates. At length d+2 the XOR of the two difference-register bits has moment λ raised to the even copy count. This is nonzero and proves both sufficiency and minimality. The statements are about limiting random-tape packets, not samples from consecutive primes.

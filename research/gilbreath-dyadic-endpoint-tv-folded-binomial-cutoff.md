# The full dyadic endpoint slice has an exact folded-binomial TV law

[Euler's weak-bias constant](https://github.com/eliottcassidy2000/math/blob/4206fd3d5f0aab6386715887916e854de0cdfed4/research/euler-gilbreath-terminal-parity-telescoping-mode.md) keeps the least-supported characters at a fixed bank size. For the entire aligned bank, all orders can instead be summed exactly, with a total-variation transition when the bank grows with the input.

Let n=BL be a power of two with B dyadic, B≥2. There are n adjacent half-gap parities of n+1 residue signs. Condition on the two endpoints, with rightmost endpoint sign e. Let the interior signs be independent with the same mean β. Take the last B fringe reads, keep the fixed apex separately, and compare the remaining m=B−1 bits with uniform, conditional on the endpoints. Define t=β^L and a=eβ^(L−1), interpreting β^0=1.

By [endpoint pooling](https://github.com/eliottcassidy2000/math/blob/b6265dfa9c2c214e3c67f6908fc8819739f0731f/research/gilbreath-terminal-parity-pooling-with-endpoint-seam.md), these B−1 bits are an invertible linear change of the relative signs Y_i=Z_0 Z_i for 1≤i<B. The independent pools Z_i have mean t outside pool zero and mean a in pool zero. In fact the nonapex Pascal rows are the orders with low digit t_index=1,…,B−1, so each contains an even number of lanes; they span the entire even-weight subspace on B lanes by independence. This proves that the change to relative signs is invertible and preserves TV against uniform.

Relative to uniform on those m coordinates, the density at a vector of plus-count j is
```
D(j) = (1+a)/2 · (1+t)^j(1−t)^(m−j)
     + (1−a)/2 · (1−t)^j(1+t)^(m−j).
```
The exact TV is (1/2) E|D(J)−1| for J~Bin(m,1/2), using just m+1 terms, not 2^m. The formula also gives any endpoint-conditioned event invariant under permuting the relative-lane coordinates; raw Pascal fringe Hamming weight is not generally that statistic.

## Two different asymptotic limits

At fixed B and fixed nonzero |β|<1, let L→∞ along allowed powers. Writing S for a sum of m independent fair signs, expansion of the density gives
```
TV = |β|^(2L)/2 · E| (e/β) S + (S²−m)/2 | + O_(B,β)(|β|^(4L)).
```
Indeed the degree-one term in t gets a factor a=(e/β)t, while the even degree-two term does not. All remaining terms are order t^4 or higher. Thus at fixed nonzero bias the two-interior-end correction contributes at the same exponential scale; it should not be dropped using the weak-β coefficient.

For the growing-bank limit let m→∞ and suppose m t²→λ∈[0,∞) and a→a₀. Then the exact limiting distance is
```
1/2 E | exp(−λ/2)[cosh(√λ Z)+a₀ sinh(√λ Z)] − 1 |,
Z standard normal,
```
after orienting t≥0 (change a's sign if the t sign is flipped). Under uniform, S/√m converges to Z. The two branch likelihoods have logarithms ±t S−m t²/2+o_P(1), by Taylor expansion. Their second moments are (1+t²)^m, uniformly bounded here, so the absolute-density deviations are uniformly integrable. In particular for fixed 0<|β|<1 the critical regime has a₀=0, and the limiting comparison is a symmetric mixture of normal shifts. If m t²→0 the distance tends to zero, even without a limit for a, by the same second-moment bound. If m t²→∞ the distance tends to one: conditional on Z_0 the mean of S is ±mt and variance is at most m; under uniform S has mean zero and variance m, so the event |S|≥m|t|/2 separates the laws by Chebyshev.

For fixed β the cutoff condition is thus B|β|^(2L) on the order of one, not B|β|^L on the order of one as a pivot-by-pivot union estimate would suggest. This is a model cutoff of the readout law, not a prime-gap mixing estimate or a source-query bound.

## Archive links

- [Positive-star parity switch](https://github.com/eliottcassidy2000/math/blob/cf8e224c77d8822652688577e43978f81278b008/research/broadcast-three-read-nontree-sharp-parity-switch.md): do not replace an unobserved branch label by a fixed choice. Here that latent label is Z_0, and the exact likelihood is a mixture.
- [Marked open-leg Smith transport](https://github.com/eliottcassidy2000/math/blob/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7/research/moonshine-general-open-leg-smith-via-chunk-transport.md): group equivalent slots only once the named marked slot is separate. Here all nonzero lanes can then be compressed to their plus count.
- [Affine Toda marked seam](https://github.com/eliottcassidy2000/math/blob/fcfb3abe6798d75e061c01ddf9f88e1b94e99555/research/qft-toda-star-marked-integral-and-coxeter-seams.md): projecting the bulk leaves a separate named comparison coordinate. Here its finite effect is the odd part a sinh.

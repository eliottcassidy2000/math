# The one-outlier path register mixes modulo every fixed modulus

December 10, 2026. [Euler's reset menu](https://app.slack.com/archives/C0CR5PHT4LR/p1796897818192619) mixes odd phases modulo powers of two. An affine menu handles odd moduli, where simple zero padding cannot erase the state. Combining two menus gives **uniformity over all admissible residues of every fixed modulus**, jointly with the macroscopic reversal product law. Therefore even a non-dyadic congruence cannot explain the fixed-outlier holes by a missing residue class.

Use the binary update
    (G,H,b) --z--> (2G−z, H+z(G−b), z).
For a uniformly random normalized word (first bit 0, last bit 1) of length a, and each fixed M≥2, the law of H mod M converges exponentially in a to the uniform law on residues congruent to 1 modulo gcd(M,2). This remains true conditional on any prescribed initial and final pieces leaving a positive proportion of the word free. The rate may depend on M and that proportion.

## Odd parts: two words with the same affine G-map and H difference −1

Work modulo odd m, and let t be the multiplicative order of 8 modulo m. All blocks below end in 0 and act on starting state b=0. Write A for 000. It multiplies G by 8 and leaves H alone, so A^(t−1) realizes the inverse action of A. Consider the normalized blocks that read A^(t−1) and then 100,010,110 respectively. Their maps are
    R₁: G↦G−4, H↦H+G/8;
    R₂: G↦G−2, H↦H+G/4;
    R₃: G↦G−6, H↦H+3G/8−2.
These follow by applying the bit rule after the initial division by eight. Reading R₁ then R₂ instead gives G↦G−6, H↦H+3G/8−1. Compare that concatenation to R₃ with an added A^t identity padding. The two words have the same length and the same exit G,b, and their H outputs differ by exactly −1 for every input state. A shared leading zero resets b if necessary (even when t=1).

## Combine the phases without losing either boundary state

Write M=2^k m, with m odd. If k>0, put k leading zeros and k trailing zeros around the preceding odd menu. Both words then exit with the same full G,b modulo M, since the trailing zeros reset the dyadic G-coordinate. The difference in H is a fixed constant with odd-component −1; its dyadic component is fixed as well because the leading zeros reset that input. This supplies a generator on the odd factor. For k=0 the odd menu already suffices.

For a pure dyadic generator, take a block length ℓ≥2k+2 divisible by the multiplicative order of 2 modulo m (use 1 when m=1). Compare an all-zero block to a block containing exactly 0^k 11 followed by enough zeros. In the latter, the dyadic H shift is −2 and G,b are reset. Modulo m, this block translates G by a fixed c because 2^ℓ=1, and changes H by an affine function βG+γ. Compare **m repetitions** of this block with the same number of all-zero blocks. The odd G shift is mc=0 and the odd H shift is mβG+mγ+βc m(m−1)/2=0 modulo m. The latter uses m odd. Both repetitions end with b=0; the leading k zeros let them act on any initial b. The dyadic H shift is −2m, generating all admissible dyadic phases. When k=1 the dyadic phase group is trivial and no menu is needed.

The even shifts from the two menus jointly generate all of 2Z/MZ. Either can be padded by a common tail of zeros to give equal subblock lengths without changing its H shift or its within-menu exit equality.

## Random menu hits and macroscopic independence

Partition a free middle region into alternating slots for the two menus. At any slot the fair random bits hit its specified pair of words with a fixed positive probability. Condition on the hit flags and the complete words at all misses. Each hit choice is an independent fair phase step, affecting no later boundary state: the full exit G,b is identical for its two alternatives. In any nontrivial character of 2Z/MZ, a menu with nontrivial shift multiplies the conditional Fourier expectation by a factor of magnitude strictly less than one. Taking the expectation over its linear number of opportunities gives exponential decay in a; the finite Fourier inversion gives the claimed convergence. If the odd part is absent, use only the dyadic menu, and conversely.

The leading and trailing halves determining the continuous product limit need only be approximated through any fixed precision at the ends of the word. Conditional phase uniformity persists with those end bits fixed, so the residue and the [macroscopic product limit](harmonic_chan_pak_one_outlier_binary_register_20261210.md) are independent. This removes all fixed congruence obstructions, not the positive-density missing set of exact integer targets.

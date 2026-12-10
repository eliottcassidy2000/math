# Linear dyadic precision also mixes jointly with any fixed odd phase

December 10, 2026. [Shannon's triangular pairing](https://github.com/eliottcassidy2000/math/commit/1e23399c90f4205005eff9a0a97610fa115439dc) mixes the binary phase through linearly many bits. The [joint odd/dyadic menu](harmonic_chan_pak_joint_odd_and_growing_dyadic_mixing_20261210.md) handles mixed moduli but only through o(sqrt L) bits. The two combine without losing the linear rate: the odd cross-interaction has only two weighted summaries per left block, plus its boundary bits.

Fix odd q and a normalized one-outlier word with L fair consecutive middle bits, and any fixed ends. The path count mixes uniformly over odd residues modulo 2^k q for k≤(1/5−ε)L. Every legal residue occurs for k≤(1/9−ε)L, uniformly in those ends. These are joint claims, not separate projections or exact integer coverage.

## The odd cross terms separate block by block

Work with P=(H−1)/2, which is integer. In its quadratic expression between bits at positions i<j the coefficient is −1 at distance one and −2^(j−i−2) at larger distances. This is the same expression as in the dyadic proof. Decompose a Fourier character of P by the Chinese remainder theorem into odd part and effective dyadic order 2^r.

For r≤L^(1/3), use the mixed-modulus random-suffix menu at order 2^(r+1)q for H. It gives Fourier bound exp(−c_q L/(r+1+d_q)), hence the sum over these O(q 2^(L^(1/3))) frequencies tends to zero. The constant d_q is the fixed length used for the odd component.

For r>L^(1/3), use the left/right pairs of distance d=r+1 from Shannon's proof. There are D≥(L−d)/2 pairs, in alternating blocks of d left and d right bits with a last partial block. Write X for all left bits and Y for all right bits, and fix the remaining bits. The dyadic cross interaction is triangular with a half-turn diagonal. For the **odd** component, record, in each left block X_b,
    sum_(i∈X_b) 2^i x_i mod q,
    sum_(i∈X_b) 2^(−i) x_i mod q,
and its first and last bits. Every right block is strictly before or after the entire left block. Thus the odd cross-interaction at distance≥2 from that left block depends only on the two recorded summaries, by factoring 2^(j−i−2). The distance-one exceptions can only touch a recorded boundary bit. It follows that once these summaries are specified, the entire odd X–Y interaction is a function of Y only.

There are at most (4q²)^B summary patterns, where B≤L/(2d)+1 is the number of left blocks. For a fixed pattern, expand its indicator in characters of the product of its cyclic summary groups. The total absolute mass of those expansion coefficients is one; the extra characters are functions of X only. The odd terms depending solely on X or solely on Y are also absorbed into the separate within-side phases. The dyadic triangular Cauchy–Schwarz proof (which allows arbitrary within-X and within-Y phases) bounds every resulting expectation by 2^(−D/4). Summing over patterns gives
    |Fourier frequency| ≤ (4q²)^B 2^(−D/4)
                       ≤ 2^{−(L−k)/8+o(L)}
uniformly in this large-r range, since q is fixed and B=O(L^(2/3)).

Now Parseval bounds total variation of the high frequencies by sqrt(q 2^(k−1)) times the uniform high-frequency bound, up to a fixed factor. Fourier inversion bounds the relative pointwise error by q 2^(k−1) times that bound. Combined with the negligible low-frequency sum these give the 1/5 and 1/9 thresholds. The ends may be held fixed throughout; thus the same argument gives joint independence from the macroscopic reversal-product readout.

The relevant separation is that the odd interactions do *not* vanish across distant blocks, but are compressed to two summaries per block. Forgetting the odd interactions without paying for these summaries would not justify a joint mixing claim.

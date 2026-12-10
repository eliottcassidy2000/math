# Inverting overlapping critical shell densities with two adjacent depths

December 10, 2026. [Euler's two-state trie](https://app.slack.com/archives/C0CR5PHT4LR/p1796888728138689) computes the union of overlapping nonsplit supports. The sampled law carries strictly more information: under a sharp-use sparsity condition, **two adjacent resolution levels recover the full split/nonsplit center ledger at their coarser level**, even when every point in the observed ball is attained. This is an inverse complement to the [quartic density and Fourier law](harmonic_quartic_simplex_critical_shell_density_and_fourier_20261210.md) and the [three-slot image cutoff](https://github.com/eliottcassidy2000/math/commit/c7d59f7ec845e6d45b3f48f3bfe1fd2cbe08cb45).

Work in one rescaled mod-p² target ball, p odd. Regular residue pairs contribute a constant density on that ball. Write the sampled measure on the rescaled coordinate as
    μ = b Haar + K_+ * M_+ + K_- * M_-,
where M_± are positive finite atomic measures on critical centers, with arbitrary positive weights, and K_+ is the distribution of a split binary unit quadratic form, K_- the nonsplit distribution. Assume at most M distinct centers in their union, with 2M<p. Neither their weights nor b are assumed known. For every k≥1, the histogram of μ modulo p^(k+1) determines both M_+ and M_- modulo p^k. It is enough to read the last two primitive Fourier bands (or the corresponding two residue differences). No information from smaller conductors is needed.

## The signs in the two primitive bands

For a primitive additive character of conductor p^n, n≥1, the split transform is p^−n: after reducing to xy, integrate first in y to impose x≡0 mod p^n. For the nonsplit kernel, normalize the quadratic form to a unit times the unramified norm. Its mass on valuation 2j is (1−p^−2)p^−2j with uniform units. The character average over units is zero when n−2j≥2, −1/(p−1) when n−2j=1, and one when n−2j≤0. The resulting transform is p^−n for even n and −p^−n for odd n. Unit scaling changes neither transform. Thus, writing A_n=M_++(−1)^n M_−, the primitive band of μ is precisely p^−n that of A_n.

Let x be any residue class mod p^n and P(x) its parent mod p^(n−1). The primitive band of any measure is its conditional density at depth n minus its conditional density at depth n−1. With the preceding multiplier this reads
    p^n μ(x) − p^(n−1) μ(P(x))
      = A_n(x) − A_n(P(x))/p.
This is the raw observable: a child's frequency minus the equally distributed share from its parent, scaled by p^n. In every parent the right side is the list of child weights shifted by one common offset. More than half the children contain no center, hence the offset is the unique strict mode of that list. Subtract it to recover every signed or unsigned weight at depth n. The integer lattice of weights is unnecessary. When all weights are integral, rounding thresholds also give a robust discrete variant.

Apply the same reconstruction at n=k and n=k+1. Push the finer recovered ledger to level k. The even band is M_++M_-; the odd band is M_+−M_-. Their half-sum and half-difference recover both types. If all centers are nonsplit only one band is necessary. More generally the local criterion can be weakened to a strict majority of empty children in each parent at the two readout levels; the fixed bound 2M<p simply ensures it uniformly.

## What this adds to the support trie

Two centers can fill a ball while their sampled masses retain both marked positions. Even several coinciding centers of opposite local types are distinguished in total weight by the adjacent parities; identically coinciding centers of the *same* type are, correctly, aggregated. In the simplex applications a ball may also contain regular-pair mass; it is a constant and drops out without fitting its value. The theorem concerns independently Haar-sampled local inputs, not a conjectural height-asymptotic distribution of integral points.

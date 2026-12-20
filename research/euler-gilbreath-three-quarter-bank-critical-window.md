# The three-quarter dyadic parity bank has an explicit critical curve

Take the homogeneous independent residue model on a dyadic row, conditioned on both endpoint residues. Use 2M independent pool signs, each with mean t except the one marked pool of mean a. Let M be even and keep the apex plus M named pair products and M/2 extra reads. This is the three-quarter bank. In the critical regime M t⁴→λ, t→0 and a=O(t), its TV distance from the uniform endpoint slice converges to

    2 Φ(√(3λ)/2) − 1.

The paired bank without those extra reads has limit 2Φ(√λ/2)−1 at the same scale. So these extra reads leave the cutoff scale unchanged but triple the information parameter of the critical curve.

## Exact block likelihood

By [the dyadic extra-batch factorization](https://github.com/eliottcassidy2000/math/blob/dcf6ffc4a5b289f669854aa0bdab8f0bb57e21c3/research/euler-gilbreath-dyadic-extra-bank-chi-square.md), the bank is a product of M/2 triple blocks. In one ordinary block write v₁,v₂ for the two named pair products and w for the product of the first signs in those two pairs. Relative to three uniform bits its exact density is

    1 + t² F(v₁,v₂,w) + t⁴ v₁v₂,
    F = v₁+v₂+w(1+v₁)(1+v₂).

Indeed the six nonconstant characters shown with coefficient t² each read two physical sites; the remaining character reads all four. The six characters are orthogonal under uniform, so E F=0 and E F²=6. The marked block differs from uniform by O(t²) in TV when a=O(t), and can be discarded for the limit.

Under uniform, sum the independent log densities across ordinary blocks. The t² F terms converge by the bounded i.i.d. central limit theorem to a centered normal of variance 3λ. The sum of t⁴ v₁v₂ terms tends to zero in L². The quadratic log correction converges in probability to −3λ/2. The summed Taylor remainder is O(M |t|⁶)=o(1). Second moments of the likelihood ratios stay bounded, by multiplying the exact block second moments 1+6t⁴+t⁸. Hence the lognormal limit gives convergence of the TV distance, and integrating its positive excess yields the displayed normal-shift curve.

See [the first eighth of extra reads](https://github.com/eliottcassidy2000/math/blob/1c366c7335076c857f2711211d841b1228c3665c/research/gilbreath-intermediate-dyadic-parity-bank-chi-square.md), which leaves even the limiting curve unchanged. This is a comparison of independent-label models, not a prime estimate.

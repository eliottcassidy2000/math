# Seeded quaternionic triangle volumes improve the worst tournament margin to n^-7/2

[The quaternionic readout](https://github.com/eliottcassidy2000/math/blob/e1fac9ade13e7043cc7721cb405c88109df8477e/research/euler-bsd-quaternion-tournament-triangle-switching.md) is a finite analogue of joint determinant tests in the [BSD manuscript](https://pdfs.assets.alphaxiv.org/2612.birch-and-swinnerton-dyer-rank-conjecturev2.pdf#page=507). [Euler's prime-grid palette](https://github.com/eliottcassidy2000/math/blob/9e86fd47e19005425611fb2f8658a3ebedf43725/research/euler-bsd-quaternion-tournament-prime-grid-margin.md) gives a sign gap of order r n^-5 at volume parameter r. The bottleneck is the common positive-definite scaling η=O(1/n). An additional **public seed of at most ceil(log₂ n) bits** improves the uniform guarantee to order **r n^-7/2**. This is an existence result for a finite catalog of masks, not an efficient deterministic catalog construction and not an arithmetic rank theorem.

Fix the round-robin colors and prime-grid vectors v_e of the cited construction. Thus |v_e|≤sqrt(3) and each triangle has |det(v_ab,v_bc,v_ca)|≥1/ℓ² with a palette prime ℓ<2n. A mask is a prescribed list of signs ε_e on unordered edges. For any tournament S form the quaternionic Hermitian matrix H with zero diagonal and H_ab=ε_ab S_ab v_ab. The extra mask multiplies each triangle determinant by a known sign ε_ab ε_bc ε_ca; its magnitude is unchanged. Use one common scale η=1/[64 ceil(sqrt(n))]. The goal is a public catalog of at most n masks such that for every S at least one makes I+ηH positive definite with a fixed spectral margin.

## Why a short seed is enough

Choose a mask with mutually independent fair signs. For fixed S and a fixed unit vector x∈H^n, the real number x*Hx is a sum of independent signed terms with coefficient at edge ab bounded by 2sqrt(3)|x_a||x_b|. The sum of squared coefficients is ≤6, since Σ|x_a|²=1. The elementary Rademacher exponential-moment bound gives
```
Pr(|x*Hx|≥u) ≤ 2 exp(−u²/12).
```
On the real sphere of dimension 4n use a 1/4-net of size at most 9^(4n); a self-adjoint operator's quadratic form on the net controls its norm within a factor two by the triangle inequality. At u=16sqrt(n), the chance of ||H||>32sqrt(n) is at most 2·9^(4n)exp(−(64/3)n) < exp(−10n). Choose n independent catalog masks. For a fixed S the chance that all fail is <exp(−10n²). Union over the 2^[n(n−1)/2] tournaments is still below one. Thus there is one catalog that works for every S.

A sender chooses a qualifying mask and sends its index; the receiver knows the catalog before the input. The index identifies which calibration sign to divide out in every triangle. On the chosen mask all eigenvalues of I+ηH lie in [1/2,3/2]. Each triangle sign still has the two-volume gap
```
4r η³ |det(v_ab,v_bc,v_ca)| ≥ c r n^(−7/2)
```
for an absolute c>0. The [existing signed-triangle error budget](https://github.com/eliottcassidy2000/math/blob/ee03f9c1e55fbe5f1b1b0cec2d353d5fb1aee74d/research/bsd-quaternion-tournament-noisy-triangle-bank.md) is unchanged after this calibration. The seed does not replace the separate named tree-edge signs used to recover the labeled tournament rather than its switching class.

## Why this is not just a better common scale for one fixed mask

For any one fixed mask in this palette, an input tournament can cancel it so that the first imaginary component is the transitive sign matrix with every upper-triangular entry +i. Test a unit vector equal to 1/sqrt(n) on the first floor(n/2) vertices and i/sqrt(n) on the rest. Within either block all real contributions vanish; across the cut, the first component contributes −2/n per pair, and the other two imaginary components have zero real part. Thus the quadratic form is at most −2 floor(n²/4)/n. Any positive-definite scale guaranteed for all tournaments with just that fixed mask must be O(1/n). The logarithmic seed changes that constraint; it is not an improvement in the real area of the prime-grid labels.

The argument only concerns signs and finite principal volume margins. It provides neither the compatible arithmetic flags nor the realization of global rational points in the BSD manuscript.

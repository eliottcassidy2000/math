# Complete binary reflected-fold distribution, at every fold and lane count

Let B=2^r and q=B+1. One word of length r with bits 0 or 1 contributes exactly one point at each residue 0 through B−1 in Z/qZ. Thus its counting measure is J−δ_(−1), where J is counting measure on the entire group. In convolution J*J=qJ, and delta translations preserve J.

For any positive fold count m, binomial folding is the m-fold convolution of that measure: each lane counts the m independently chosen bits in that lane. Equivalently decompose the m×r binary rectangle into rows instead of columns. Therefore

    (J−δ_(−1))^(*m) = [((q−1)^m−(−1)^m)/q] J + (−1)^m δ_(−m).

All residues have the same count except one, at t=−m modulo q; its deviation is exactly (−1)^m. This formula counts actual residue fibers, not formal matrices. It also follows from every nontrivial Fourier mode being the same signed character evaluated at −1.

At binary first excess m=3, the maximum is 4^r−2^r+1, attained at exactly 2^r residues; the sole nonmaximal count is 4^r−2^r at t=−3. The central digits 1,2 give an untranslated binary word plus B−1, so their residues fill exactly those 2^r maximizers, once each. Unlike the higher-radix central parity result, there is no further selection among central words in binary. This holds for every r>=2; the formula itself holds already at r=1.

More generally, for all odd m the exceptional point is the unique loser, while for all even m it is the unique winner. No numerical search is needed.

Source: [the radius-three local repairs at radices 6,7,8](https://github.com/eliottcassidy2000/math/commit/a7bcce32a10a8647a90e7cdf503e7d9cacb2ec5e) suggested testing whether the smallest radix needs any local bank in the first place. It does not. Three archive comparisons: [anti-trace carry coupling](https://github.com/eliottcassidy2000/math/commit/ca6d74b2ce4c1bbcaf3c2b4085ca8dcdfec4e77e) retains a reflected wrap; [Golay excursion-depth count](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/euler_golay_excursion_depth_vs_carry_exact_eleven_identity_20261212.md) distinguishes a marked exception from homogeneous mass; [binary register and position clock](https://github.com/eliottcassidy2000/math/commit/47d5a08f82cc8895004712dea84c3dd0917ca671) separates the mark from its full lift. The binary argument concerns folded residue fibers, not digits of pi.

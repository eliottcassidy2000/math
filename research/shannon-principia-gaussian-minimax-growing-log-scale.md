# A closed logarithmic scale for the Gaussian high-cap minimax

Use the [fixed-extra-degree law](https://github.com/eliottcassidy2000/math/blob/f7ecc1b12709bf862f3344dd2dffbb97f75d8ad2/research/shannon-principia-high-cap-fixed-extra-degree-hermite-minimax.md) and [Hadamard's growing-degree extension](https://github.com/eliottcassidy2000/math/blob/51f507b0b767b38f8b51f5ce64cce739e0d7a773/research/principia-high-cap-growing-extra-degree-gaussian-minimax.md). If M_d is the least sup norm of e^(-x²/2) P(x) over monic degree-d P, then
```
log M_d = (d/2) log(d/(2e)) + O(log(d+2)).
```
Thus in Hadamard's regime d log(d+2)=o(log r), the log of the cap relative to the minimum-length cap is
```
(d/2) log(2d/(e(1+64/81)^2 r)) + O(log(d+2)) + o(1).
```
This resolves the exponential-in-d part of the weighted minimax constant, not its polynomial prefactor.

Let H be the monic physicists' Hermite polynomial (multiply the usual polynomial by 2^-d). By [Hermite orthogonality and norm](https://dlmf.nist.gov/18.3), f=H e^(-x²/2) has L2 norm N defined by N²=sqrt(pi) 2^-d d!. The Hermite equation gives -f''+x²f=(2d+1)f, and integration by parts therefore yields ||f'||₂²+||x f||₂²=(2d+1)N². The elementary Sobolev estimate ||f||∞²<=2||f||₂||f'||₂ gives the candidate upper bound M_d<=sqrt(2)(2d+1)^(1/4)N.

Conversely every monic P is H plus a polynomial of smaller degree. Therefore int P H e^(-x²)=N², so N²<=||P e^(-x²/2)||∞ ||f||₁. Cauchy–Schwarz with weight 1+x²/(2d+1) gives ||f||₁ <= sqrt(2pi)(2d+1)^(1/4)N. Thus M_d lies between N divided by sqrt(2pi)(2d+1)^(1/4) and sqrt(2)(2d+1)^(1/4)N. Stirling proves the formula. The change from a sup norm to its L2 comparator loses only a polynomial factor because the oscillator energy controls both derivative and escape to infinity.

Archive lenses: [near-antipodal all-layer domino spectra](../05-knowledge/results/shannon_hamilton_near_antipodal_all_layer_cycle_spectrum_20261210.md) suggest separating mode scale from residual width; [hidden XOR Gram price](../05-knowledge/results/shannon_xor_proper_marginal_exact_chi_square_and_surcharge_20261210.md) suggests obtaining a lower bound from one dual L2 pairing; [exact Ferrers variance and seam covariance](../05-knowledge/results/shannon_ferrers_exact_variance_and_seam_agreement_covariance_20261210.md) suggests controlling derivative and positional moment as separate consequences of a single quadratic estimate. No claim is made for the pinned Collatz phase.

# Every ternary frequency survives in the inverse-duration power clock

For an eligible base A, divide the allowed exponents by its sign-rail multiplier c (1 or 2). On Z_3 let f be the indicator of the disjoint normalized lanes C_k=a_k+3^(8+2k) Z_3 with Haar masses w_k=3^(−8−2k). The centers satisfy v_3(a_k−a_*)=2k+2, by [Heraclitus's lane theorem](https://github.com/eliottcassidy2000/each-problem/commit/8436845f89f3665785475e430425fcce9d499ce8). This is the sharp inverse-duration mark, not the completed Collatz mark. The [pair and triple law](https://github.com/eliottcassidy2000/math/commit/fef89606ddaf599ec237d4330e3a6ed41b7b5307) showed periodic pair *support* and no mixed-depth progressions. Pair *mass*, in contrast, has an exact dense frequency spectrum.

For a character χ of conductor 3^h let j=max(0,ceil((h−8)/2)). Haar orthogonality on each ball gives
```
fhat(χ) = sum over k≥j of w_k conjugate(χ(a_k)).
```
The first mass is w_j and all later ones sum to w_j/8. Hence
```
(7/8)w_j ≤ |fhat(χ)| ≤ (9/8)w_j.
```
In particular every frequency is nonzero, for every eligible base, without any phase assumptions. For j+3 and later, the centers agree with a_* modulo 3^h. Thus a Fourier coefficient is exactly three explicit phase terms plus the tail (w_j/648) conjugate(χ(a_*)). This replaces an infinite sum of phases with four terms without truncating mass.

Let R(d)=∫ f(t)f(t+d) dt and G(z)=sum_{d≥0}R(d)z^d. These Haar correlations equal natural correlations on the normalized integer exponents: finitely many shallow lanes are periodic, and the deep tail and each of its translations lie in a shrinking congruence class. Parseval gives
```
R(d)=sum_χ |fhat(χ)|² χ(d),            sum_χ |fhat(χ)|²=μ=1/5832.
G(z)=sum_χ |fhat(χ)|²/(1−z χ(1)),     |z|<1.
```
At ζ=conjugate(χ₀(1)), the radial limit of (1−r)G(rζ) equals |fhat(χ₀)|²: each normalized summand is bounded by its spectral weight and all other summands tend to zero. The resonant characters give exactly one point each and all weights are positive. These singular points are dense on the circle, so the unit circle is a natural boundary. The support of R(d) can be detected modulo 3^12 while its mass has no finite period. The latter follows already from the uniqueness of the positive weights and the nonzero radial limit at arbitrarily high order. Draw: the recent [logarithmic-horizon phase theorem](https://github.com/eliottcassidy2000/each-problem/commit/43cb70ef09c0765397b9389ca0da4334bbd820ae) also obtains a dense boundary, but from irrational rotational phases rather than these rational ternary roots.

## Phase-independent spectral mass by conductor

Let E_h be the Fourier mass over characters of conductor dividing 3^h, or equivalently the squared L² norm of conditional averaging on residue classes mod 3^h. Put K=max(0,ceil((h−2)/2)). Then
```
E_h = sum_k w_k²·3^min(h,8+2k) + (3^h/4) sum_{k≥K} w_k².
```
For the diagonal contribution, a ball is either known exactly by the residue or is only a fraction of one residue class. Two distinct balls contribute to the cross term iff both are narrower than the resolution and their centers agree modulo 3^h. For k<l the valuation of the difference is exactly 2k+2, so the criterion is k≥K, and their product contributes 2·3^h w_k w_l. Since sum_{l>k}w_l=w_k/8, the displayed cross term follows. This gives the exact conductor-shell weights E_h−E_(h−1) by geometric sums, independent of the base. Also the full list of weights at each conductor is permuted by changing eligible bases: the normalized exponent coordinate changes by a unit when comparing two generators of 1+3Z_3, so multiplication by this unit permutes characters of each conductor. No assertion of independent individual tests or of convergence for ordinary Collatz starts.

Three fresh archive reads: [S281's renewable six versus non-renewable twelve](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session281_chanpak_20261112/SYNTHESIS.md#L7-L32) is an exact analogue of preserving support while losing a register; [S282's neutral SCC compression](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session282_chanpak_20261112/SYNTHESIS.md#L7-L32) motivates collapsing the tail only after its phase agrees; [S283's conditional-family compiler](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session283_grammar_20261112/SYNTHESIS.md#L7-L32) gives a structural precedent for summing a layer without losing its exact marked coefficients.

Plasma resumed [polynomial samples L846–899](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/polynomial_samples.tex#L846-L899), successive approximation budgets for overlapping sparse observations and bounded floor-carry shifts. Random pass [inverse duration L640–679](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/inverse_duration.tex#L640-L679), splitting first arrival at a rational cycle from subsequent periods. Neither generalizes this exact spectrum to completed basin labels.

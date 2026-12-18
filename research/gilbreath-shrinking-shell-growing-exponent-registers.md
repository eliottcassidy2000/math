# Growing exponent registers inside thin drift shells

[Euler’s finite marked law](https://github.com/eliottcassidy2000/math/blob/6b6c3d7d3a24653af438c4b82dded9d9fd69008c/research/gilbreath-shrinking-shell-marked-exponent-residue-law.md) extends to growing registers. There are two different costs: if every exponent is marked, the rotation itself is rescaled; if at least two exponents are left unmarked, they can resolve the thin shell at full precision while the other registers grow substantially faster.

Fix a prime support of size k≥2 and a sign, and set T=log X, a_i=log p_i. Let η>0 be the effective discrepancy exponent from the [shrinking-shell theorem](https://github.com/eliottcassidy2000/math/blob/f7d5fc8270dac0fdcb06f36ed384748ea5c9f734/research/gilbreath-shrinking-primorial-shell-power-saving.md) for the designated prime pair. A log-shell has width 0<ℓ≤1. The estimates below are uniform in the named residue values and apply also after fixed log-share floors with sum below one and fixed relative subshells of positive width.

**All k exponents marked modulo a common m=m(T).** Relative to the uniform predicted count in one class, the error is
```
O( m/T + m^(1+η)/(ℓ T^η) ).
```
Thus the entire register is uniform in total variation if m^(1+η)=o(ℓ T^η). The residue classes retain the same limiting distribution of log-depth and shares even uniformly conditional on the class. To prove it, translate to the first positive exponent in each named class above its share floor. The translations total TΣv_i+O(m). Substitute e_i=r_i+mf_i, f_i≥0, and apply the shell law after dividing the translated log radius and window width by m. The width is ℓ/m, the radius is (T/m)(1−Σv_i)+O(1), and the uniform saving in that rescaled radius gives the stated error. The shift from f_i≥0 to f_i≥1 is only a fixed translation in the rescaled variable.

**Two free exponents.** Now leave two designated exponents unmarked. The remaining k−2 exponents (or any subset of them) can have separate moduli m_i, with unmarked additional exponents treated as m_i=1. Put D=∏ m_i and m*=max m_i (1 if the list is empty). The relative per-class error is now
```
O( m*/T + 1/(ℓ T^η) ).
```
In particular the marked registers can grow as any m_i=o(T), with no further narrowing of the eligible shell. This gives uniform total-variation convergence for the discrete registers and the same geometric limits conditional on any named class. The free exponents are a deliberate part of the sampler, not bits that can later be reconstructed by this statement.

For the proof, shift the free exponent floors (unit steps) and the other exponent floors (steps m_i), leaving residual log radius R=T'−Σ_(i≥3) a_i m_i f_i with T'=(1−Σv_i)T+O(m*). For each box choice of the latter f_i, the free pair gives
```
ℓ R_+/(a_1 a_2) + O(1+R_+^(1−η))
```
for R≥0; the bounded cases R≤ℓ are absorbed into the O(1). There are O(T^(k−2)/D) relevant choices because m*=o(T) and k is fixed. Thus the accumulated error is O(T^(k−1−η)/D). For the main term, sum the positive-part linear function over the rectangular mesh of side a_i m_i. Replacing it by its integral incurs O(m* T^(k−2)/D), since on each tile it changes by only O(m*), and the union of nonzero tiles has volume O(T^(k−2)). The integral is T'^(k−1)/((k−1)!·∏_(i≥3) a_i m_i). Including the free pair's prefactor gives the claim. Summing the uniform relative error over all D classes proves total variation even when D→∞. Comparing fixed relative subshells and fixed orthants yields the joint log-depth and simplex limit.

For a growing auxiliary prime bank, a sufficient condition for the first theorem is that the common order of the reduction homomorphism satisfies the displayed bound on m. In the second theorem one may instead read the **partial drift product** of the marked factors, without the two free ones: its auxiliary orders can grow up to the m*=o(T) condition. In both cases the induced discrete law is uniform on the *joint* image coset, by contraction of total variation under the group map; separate prime marginals still need not be independent. The results concern wheel phases, not actual primes.

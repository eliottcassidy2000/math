# Sufficient reciprocal Pick budget detects every Artin failure

The seminar's real-argument Pick test gives a qualitative criterion, and its linear-depth result shows why too few far-right readings pass unconditionally. The converse witness scale is linear for **all failures**, not only negative boundary atoms. The essential parameter is the reciprocal budget of the observed nodes, independent of their spacing.

Let \(D_\rho(s)=\Lambda'_\rho/\Lambda_\rho(s)\) for an Artin representation as in the [prime-side Gram criterion](artin_joint_holomorphy_grh_single_prime_toeplitz_tower_20261210.md). For a finite set \(S\) of distinct real nodes \(n\ge2\) write \(B(S)=\sum_{n\in S}1/n\). If joint Artin holomorphy and GRH fail, there is a finite \(B_\rho\) such that **every** finite \(S\) with \(B(S)\ge B_\rho\) has a non-PSD Pick matrix
\[
\left(\frac{D_\rho(n_i)+\overline{D_\rho(n_j)}}{n_i+n_j-1}\right).
\]
Consequently, for any starting integer \(P\), a block from \(P\) through \(C_\rho P\) detects a failure once \(C_\rho\) is large enough, including off-line zeros and poles. This matches the unconditional lower bound of order \(P\) in depth, up to representation-dependent constants. The proof does not give a universal numerical value of \(B_\rho\).

## Anchor the interpolant by absorbing its own norm

If a set passes, the finite Nevanlinna–Pick interpolation in the seminar's criterion produces \(h\) analytic with nonnegative real part in \(\Re s>1/2\), agreeing with \(D_\rho\) on \(S\). A positive-real function has, on \(\Re s>3/2\),
\[
\sup\left|\frac{h(s)}{(s+1)^2}\right|\le C\,|h(2)|.
\]
Indeed subtract \(i\Im h(2)\), normalize its positive real value at 2 to one, and apply the Schwarz lemma after the Cayley map \((s-2)/(s+1)\). The difference \(|s+1|^2-|s-2|^2=6(\Re s-1/2)\) bounds the resulting ratio by a constant times \(|s+1|^2\) in that half-plane. If \(\Re h(2)=0\), the function is imaginary constant and the estimate holds directly.

The Euler and gamma formulas give \(D_\rho(s)=O_\rho(\log(2+|s|))\) in the same region. Hence
\[
f(s)=\frac{h(s)-D_\rho(s)}{(s+1)^2}
\quad\text{is bounded there by } C_\rho(1+|h(2)|).
\]
For bounded analytic functions on \(\Re s>3/2\), each zero at \(n\) can be divided out by its half-plane Blaschke factor \((s-n)/(s+n-3)\) without increasing the bound. Thus for fixed \(s\) in this half-plane,
\[
|f(s)|\le C_\rho(1+|h(2)|)
 \prod_{n\in S}\left|\frac{s-n}{s+n-3}\right|
 \le C_\rho(1+|h(2)|)e^{-c_s B(S)}
\]
for some \(c_s>0\). The last inequality follows directly from
\(1-| (s-n)/(s+n-3)|^2=4(\Re s-3/2)(n-3/2)/|s+n-3|^2\).
At \(s=2\), the factor multiplying \(1+|h(2)|\) can be made below \(1/2\) by a fixed budget. Absorb it to bound \(h(2)\) **independently of how far right the nodes sit**. This is why no extra logarithmic factor in the block length is required.

## Finish by compactness

If there were passing sets with reciprocal budget tending to infinity, their interpolants would have uniformly bounded \(h(2)\), hence a normal-family limit on \(\Re s>1/2\). The quantitative bound just proved forces that limit to equal \(D_\rho\) at every fixed point with \(\Re s>3/2\), so it is the original meromorphic function throughout by uniqueness. It has nonnegative real part, and the prime-side Gram criterion then gives both conclusions, contrary to the assumed failure. This proves the existence of the threshold. Consecutive nodes from \(P\) to \(C_\rho P\) contribute \(\log C_\rho+o(1)\), so choosing \(C_\rho\) slightly larger than \(e^{B_\rho}\) yields the asserted linear-order witnesses.

The lower and upper statements together distinguish a single remote small Gram block from a coordinated collection with enough harmonic weight. A pole does not require near-coincident samples, and moving the entire observation region far to the right does not change the required reciprocal budget.

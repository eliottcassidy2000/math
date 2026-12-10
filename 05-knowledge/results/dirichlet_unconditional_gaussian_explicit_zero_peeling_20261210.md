# Gaussian ordinate localization gives an unconditional finite-layer zero peeling rule

The [Gaussian abscissa observable](dirichlet_zero_abscissa_gaussian_parabola_ordinate_readout_20261210.md) exposes only the largest positive parabolic score in one window. Its **complex output** nevertheless retains every mode above any fixed positive score threshold. Expose and subtract the maximal layer, then repeat. For a fixed ordinate center there are only finitely many layers to remove. Scanning the integer centers recovers every Dirichlet zero and its multiplicity, with no GRH, LI, horizontal gap, or analytic continuation of the observed data required.

This is an infinite-data reconstruction via limits, complementary to the [sparse-prime Mellin continuation reconstruction](dirichlet_zero_divisor_unconditional_sparse_prime_band_readout_20261210.md). It is not a finite-time zero certifier and does not give GRH.

## The finite score window

Use exactly the Mangoldt gate and log-Gaussian average of the ordinate readout, with \(\eta=1\). For an integer center \(\tau\) it equals
\[
 \mathcal G_\tau(u)
 =\sum_\rho a_\rho e^{u z_\rho(\tau)}+O(1),\qquad
 z_\rho(\tau)=w+\frac12w^2,\quad w=\rho-i\tau,\quad
 a_\rho=-m_\rho J(2-\rho).
\]
The coefficients are absolutely summable and nonzero. Here \(J\) is the compact gate's Mellin multiplier; the log-weighted Mangoldt convention is essential because it has constant coefficients \(a_\rho\), not just asymptotic ones. The map \(w\mapsto w+w^2/2\) is injective for \(\Re w>0\), because two distinct inputs yielding the same value would sum to \(-2\). For any \(r_0>0\) only finitely many modes have \(\Re z_\rho>r_0\): since \(0<\Re\rho<1\), the negative quadratic term in \(\Im\rho-\tau\) excludes all sufficiently large distances from \(\tau\).

## Exact layer extraction

Given the current residual \(R(u)\) after subtracting any already recovered finite list, compute
\[
 d=\limsup_{u\to\infty}\frac{\log(1+|R(u)|)}u .
\]
If \(d\le r_0\), stop. Otherwise the maximum score is attained at finitely many zeros, the next scores are separated from it by a positive distance, and
\[
 e^{-du}R(u)=\sum_{\Re z_\rho=d}a_\rho
                           e^{i\,\Im z_\rho\,u}+o(1).
\]
The equality of \(d\) with that score follows because the leading finite sum has positive mean square and the lower layers are exponentially smaller. Now compute the ordinary Fourier–Bohr average of the left side at frequency \(\omega\):
\[
 b(\omega)=\lim_{U\to\infty}\frac1U
   \int_1^U e^{-i\omega u}e^{-du}R(u)\,du .
\]
It is nonzero precisely at the finite layer's frequencies, and equals their individual coefficient \(a_\rho\). Distinct frequencies cannot collide within a layer by injectivity of the quadratic map. Solve \(w+w^2/2=d+i\omega\) for its unique root with positive real part, set \(\rho=w+i\tau\), and read \(m_\rho=-b(\omega)/J(2-\rho)\). Subtract the recovered exponentials \(b(\omega)e^{(d+i\omega)u}\) from the **unscaled** residual and repeat. Subtracting the complete exponential, rather than a normalized leading approximation, is what lets smaller real scores survive. The bounded error is unchanged. The finite-score property proves termination in finitely many layer operations for this \(\tau,r_0\).

Take \(r_0=1/4\). Every zero with \(\Re\rho\ge1/2\) has some integer \(\tau\) at distance at most \(1/2\) from its ordinate, and there its score is
\[
 \Re\rho+\tfrac12\big((\Re\rho)^2-(\Im\rho-\tau)^2\big)\ge1/2>r_0.
\]
Thus the integer windows recover all such zeros, including arbitrarily high ordinates. The functional equation and conjugation supply the left half (for a given primitive character \(\rho\mapsto1-\overline\rho\)), with multiplicities. Repeated appearance in neighboring windows is just repeated recovery of the same \(\rho\). The Gaussian can always use the finite truncation of the source proof; any bounded arithmetic approximation error remains bounded and does not affect the extracted positive-score layers.

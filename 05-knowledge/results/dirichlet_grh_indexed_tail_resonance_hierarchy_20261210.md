# Indexed higher tail energies recover additive relations among zero ordinates

Euler's indexed lag kernel retains pairwise shared ordinates that a scalar prime energy discards. The same critical normalization yields an exact hierarchy: three indexed probes detect signed zero triples, and the full hierarchy detects every finite integer relation among the retained positive ordinates. The result is conditional on GRH, but **assumes no linear independence**; linear independence is what the higher report can test.

Use the log-free compact prime gate with Mellin multiplier \(J(s)\) nonzero on the critical line, for primitive Dirichlet characters or the principal channel after subtraction. Let \(a_\chi(\gamma)\) denote the coefficient of \(e^{i\gamma u}\) in the GRH explicit series (combine equal frequencies within each channel), and center the rescaled reading by
\[
 G_\chi(u)=e^{3u/2}F_\chi(e^u)-\frac{a_\chi(0)}u .
\]
Then
\[
 G_\chi(u)=u^{-1}\Big(\sum_{\gamma\ne0} a_\chi(\gamma)e^{i\gamma u}+o(1)\Big),
 \qquad \sum_{\gamma\ne0}|a_\chi(\gamma)|<\infty.
\]
These are the same uniformly absolutely convergent modes used for the [critical cumulative energy](dirichlet_grh_cumulative_energy_critical_log_threshold_20261210.md). For nonzero frequencies in a channel the coefficient is a nonzero multiple of the zero multiplicity because the gate has no line zeros.

For \(r\ge2\), pick indexed channels \(\chi_j\), arbitrary fixed real lags \(h_j\), and signs \(\epsilon_j\in\{+1,-1\}\). Superscript \([+]\) means leave a complex reading unchanged; \([-]\) means conjugate it. Then
\[
 \boxed{\displaystyle
 \lim_{U\to\infty} (r-1)U^{r-1}
   \int_U^\infty\prod_{j=1}^r G_{\chi_j}(u+h_j)^{[\epsilon_j]}\,du
 =
 \sum_{\substack{\gamma_j\ne0\\\sum_j\epsilon_j\gamma_j=0}}
 \prod_{j=1}^r
   a_{\chi_j}(\gamma_j)^{[\epsilon_j]}e^{i\epsilon_j\gamma_j h_j}.}
\]
Here the sum is over supported frequencies in the specified channels. For \(r=2\) with signs \(+,-\), it is the pairwise Gram readout with the bias removed. For \(r=3\) with \(+,+,-\), a single coefficient reads whether \(\gamma_1+\gamma_2=\gamma_3\).

**Proof.** A fixed lag replaces \(1/u\) by \(1/(u+h_j)=u^{-1}(1+O(1/u))\) and multiplies each mode by its lag phase. The rescaled error integrates to \(o(1)\) after multiplication by \((r-1)U^{r-1}\). For a fixed sum of frequencies \(\omega\),
\[
 (r-1)U^{r-1}\int_U^\infty e^{i\omega u}u^{-r}\,du
 =1\quad(\omega=0),\qquad O_r((|\omega|U)^{-1})\quad(\omega\ne0)
\]
by integration by parts in the latter case. Each integral is bounded in absolute value by 1. Absolute summability of the product coefficients then permits dominated convergence over the entire tuple set, with no spacing or independence requirement.

## Why the marks are necessary

For the limiting continuous function of all \(h_j\), Fourier–Bohr extraction at the signed frequency tuple \((\epsilon_j\gamma_j)_j\) returns **one** product of amplitudes, not a sum vulnerable to cancellation. This follows by the same finite-truncation orthogonality in each lag followed by absolute summability. The function is invariant under adding the same lag to all coordinates, so only \(r-1\) independent marks are needed. Positive rational dilations \(e^{h_j}\) give a dense set of lag queries.

Allow channels and signs so that each retained positive ordinate can appear with either coefficient sign, using the conjugate of a reading if needed. For any finite integer relation among distinct such ordinates, repeat its indices with the prescribed signs; the marked coefficient is nonzero exactly when their signed sum vanishes. Consequently, after excluding the trivial tuples whose signed counts balance separately at each absolute ordinate, all these readouts vanish iff the retained positive ordinates are rationally linearly independent. Shared ordinates across characters remain visible at order two. This is a conditional spectral dictionary and cannot certify GRH or LI from a finite number of observed lags.

## One sparse integer schedule, and exact removal of the bias by square dilations

[Gauss's sparse lag inversion](dirichlet_grh_lagged_rational_energy_recovers_spectral_ordinates_20261210.md) extends to all marks at once. With the last lag zero, evaluate the complete limiting kernel along
\[
 h_j(m)=m^{2j-1}\log4+m^{2j}\log9,\qquad 1\le j<r,\quad m=1,2,\ldots .
\]
These are ordinary integer *square* dilations after exponentiating. To recover a target frequency tuple, multiply each reading by the conjugate of its target exponential at these lags and take the Cesàro mean in \(m\). For a distinct tuple at least one coordinate differs by a nonzero \(\delta\); then \(\delta\log4/(2\pi)\) and \(\delta\log9/(2\pi)\) cannot both be rational. Since the exponents \(2j-1,2j\) are disjoint across marks, the resulting difference phase is a polynomial with an irrational nonconstant coefficient. Weyl's polynomial equidistribution removes that alias. Absolute convergence permits this averaging over all frequency tuples. There is thus one integer schedule for the whole \(r-1\)-lag array, not a requirement to sample a dense independent grid. Each \(m\)'s tail limit is taken before the Cesàro mean.

One also need not know the square/central bias to suppress it. Replace \(F_\chi(X)\) in a given channel by either of the two rational signed filters
\[
 F_{\chi,\lambda}(X)=\lambda^{3/2}F_\chi(\lambda X)-F_\chi(X),\qquad
 \lambda=4\text{ or }9 .
\]
The rescaled GRH reading has the same leading series with each mode multiplied by \(e^{i\gamma\log\lambda}-1\). At frequency zero it cancels, since the sole difference between the two \(1/\log X\) factors is of lower order. At every nonzero frequency at least one of the two filters retains it, again by irrationality of \(\log4/\log9\). The coefficients \(\lambda^{3/2}\) are integers. One can therefore build the resonance hierarchy from rational residue readings before any explicit subtraction or determination of central multiplicity. For even \(r\) the finite, uncentered filtered integrals for nonprincipal residue contrasts in this construction are rational in real residue coordinates: after \(X=e^u\) their measure and normalization multiply the product of rational gates by the integer power \(X^{3r/2-1}\,dX\) on each prime-knot piece. This rational finite evaluation and the spectral tail limit are separate statements.

## Uniform finite-octave implementation

For nonnegative lags put \(W_{\mathbf h}(u)=\prod_j(u+h_j)^{-1}\). Normalize the product integral on \([U,2U]\) by \(\int_U^{2U}W_{\mathbf h}(u)du\). Resonant terms integrate with normalized weight 1; for \(\omega\ne0\), integration by parts gives an absolute normalized contribution at most \(2W_{\mathbf h}(U)/(|\omega|\int_U^{2U}W_{\mathbf h})\le 2^{r+1}/(|\omega|U)\), since \(W_{\mathbf h}(2U)\ge2^{-r}W_{\mathbf h}(U)\). Truncating to finitely many modes first and then using absolute summability gives convergence uniformly over all nonnegative lag vectors. The sparse schedule can therefore use the first \(N(U)\) probes for any \(N(U)\to\infty\), with no iterated lag limit and no integral to infinity.

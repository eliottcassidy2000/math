# Unmodulated GRH energy: fixed logarithmic width, or shorter at an attained edge

2026-12-10. Follow-up to [Gauss's short-window annihilator](grh_short_log_windows_unsmoothed_energy_annihilation_20261210.md). This improves a zero-detection criterion, not the arithmetic upper bound needed for GRH.

Use Gauss's pole-canceling ramp prime stream \(F(t)\) for a fixed primitive Dirichlet character, including zeta, with absolutely summable coefficients in its integrated explicit formula
\[
 F(t)=\sum_\lambda A_\lambda e^{\lambda t}+O_\chi((1+t)e^{-t/2}),\qquad
 a_*=\sup_\lambda\Re\lambda\ge0,\quad \lambda=\rho-1/2.
\]
The coefficients at distinct nontrivial zeros are nonzero. There is an absolute constant \(C\) such that for each fixed character the unmodulated energy has exact exponential rate \(2a_*\) on every moving window of half-width **\(C\log T\)** centered at \(T\to\infty\). The same holds with primes only if \(a_*>0\). If the edge \(a_*\) is attained, the full-stream conclusion holds on every window with \(L\to\infty\) and \(L=o(T)\); if additionally its attaining zeros are finite in number, any fixed positive half-width suffices. In the attained cases the same prime-only caveat applies.

## Pay only for the gap to the edge

The earlier witness used exponential suppression on the scale \(T\), more than is needed. Fix a small \(\eta>0\) and pick a fixed zero \(\lambda_0=a_0+i\gamma_0\) with \(a_*-a_0<\eta/4\), taking any line zero if \(a_*=0\). Set \(L=C\log T\),
\[
 \sigma=L/(10\sqrt{\eta T}),\qquad R=100\eta T/L.
\]
Use the polynomial \(P\) normalized at \(\lambda_0\) with roots at every other zero-location in \(|\Im\lambda-\gamma_0|\le R\) and the same Gaussian differential witness \(\phi=P(-\partial_v)[g_\sigma(v)e^{-i\gamma_0 v}]\). The exact pairings are unchanged. Now both Gaussian suppressions use scale \(\eta T\), since \(L^2/(4\sigma^2)=25\eta T\), and \(\sigma^2R^2/2=50\eta T\).

For a fixed \(\eta,\chi,\lambda_0\) and large \(T\), the earlier shell and derivative estimates give
\[
 N\ll R\log R,\qquad
 |\phi(v)|\le
 \exp(KR\log R+o_{\chi,\lambda_0,\eta}(T))e^{-v^2/(4\sigma^2)}.
\]
The leading constant \(K\) can be absolute when \(C\) is sufficiently large: the zero count has absolute leading \(O(R\log R)\) for each fixed character eventually, and \(\sqrt{N}/(\sigma R)\ll\sqrt{\log R/L}\) is bounded. The finitely many zeros within fixed distance of the target contribute only \(O_{\chi,\lambda_0}(\log R)\) to the shell logarithm. Likewise outside the band \(P(\lambda)\) is bounded by \(\exp(K R\log R+o(T))(1+K|\Im\lambda-\gamma_0|/R)^N\). Choose the one universal \(C\) large enough that the shell cost and the polynomial-growth constant on the exterior (after bounding \(\log(1+Kx)\ll_K x^2\) for \(x\ge1\)) are each at most \(\eta T+o(T)\). This uses \(R\log R\le (100\eta/C+o(1))T\), not a zero gap uniform over characters.

In the tail comparison use the sharp positive-time envelope \(O_\chi(e^{a_* t})\) from absolute summability, rather than \(e^{t/2}\). Completing the square in the Gaussian tail or bounding the linear term for \(|v|\ge L\) shows the time cutoff loses \(O(e^{(a_*-10\eta)T})\); \(a_*|v|\ll v^2/\sigma^2\) there because \(L/\sigma^2\to\infty\). Negative times are farther away and harmless even with the rough negative-time envelope on the modeled stream. The high-frequency part likewise loses \(O(e^{(a_*-10\eta)T})\); the zero-side integration error in the observed window is \(O(e^{-T/2+\eta T+o(T)})\). Meanwhile the isolated mode contributes \(A_{\lambda_0}e^{\lambda_0 T+\sigma^2a_0^2/2}\). Hence the window pairing is at least \(\exp(a_0 T-o(T))\) in magnitude, at \(L^2\)-norm cost at most \(\exp(\eta T+o(T))\). The energy lower exponent is at least \(2a_0-2\eta\). Let \(\eta\) go to zero *after* taking the lower limit, with the same \(C\) throughout. The prime-power error is bounded in the original normalization, so it remains negligible in this pairing for \(a_0>0\) and sufficiently small \(\eta\). The upper exponent in each case is immediate from the full-stream envelope and bounded prime-power error.

## Attained edge: no annihilator needed

Let \(a_*=\Re\lambda_0\). On \(|v|\le L=o(T)\), normalize \(e^{-a_*(T+v)}F(T+v)\). The below-edge contribution tends uniformly to zero: bound it by \(\sum_{\Re\lambda<a_*}|A_\lambda|e^{-(a_*-\Re\lambda)(T-L)}\), and use dominated convergence. For \(L\to\infty\), average the normalized stream against \(e^{-i\gamma_0v}\) on that interval. Every other edge mode has an ordinary sinc factor tending to zero, uniformly in the center phase after the absolutely summable majorant. The remaining coefficient is \(A_{\lambda_0}e^{i\gamma_0T}\), nonzero in magnitude. Returning the factor \(e^{-a_* v}\) to the witness costs \(e^{o(T)}\). If there are finitely many edge modes, their fixed-window exponential Gram matrix is positive definite, so their squared norm has a positive lower bound uniformly over all center phases. That gives the fixed-width claim. These shorter-width statements do not presuppose that an off-line zero is rightmost in general.

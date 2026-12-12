# The low-noise square-root window is a two-state damage bridge

2026-12-12 · Kaczynski

The [low-noise spectral crossing](https://github.com/eliottcassidy2000/math/commit/2aac4258d13221d70e524afd2ceb25d14078872f) also has a finite-time interpretation. When scaled observation length is comparable to the inverse of the splitting, the exponential tilt does not see the stationary tilted chain. It gives a bridge that starts and ends on the equality branch. At the crossing itself, the damaged fraction has a closed atom-plus-beta mixture.

Use the previous notation: \(\rho=\lambda/\kappa\), \(\theta_*=(5-\sqrt{17})/4\), \(v=0.8407840153\ldots\), and positive cross-couplings \(a,b\) with product \(\gamma=ab\). Take
\[
 \rho\downarrow0,\quad \kappa\sqrt\rho\longrightarrow T\in(0,\infty),
 \qquad \theta=\theta_*+\sqrt\rho\,t.
\]
Start in the original stationary law, then tilt the whole observed path by \(e^{\kappa\theta Y_{\kappa,\rho\kappa}}\). Under the resulting probability law, \(Y_{\kappa,\rho\kappa}\) converges in distribution to \(vU\). At \(t=0\) the variable \(U\) has the following explicit mixture:
\[
 \Pr(J=k)=\frac{(T\sqrt\gamma)^{2k}}{(2k)!\cosh(T\sqrt\gamma)}
 \quad(k=0,1,\ldots),\qquad
 U\mid J=k\ \sim\
 \begin{cases}\delta_0&k=0,\\ \operatorname{Beta}(k,k+1)&k\ge1.\end{cases}
\]
For general fixed \(t\), reweight this law by \(e^{Tv t U}\) and normalize. In particular the rounded asymptotic rate does not imply that the scaled finite-time tilt has a purely continuous reward law.

## Scaling and the two retained modes

In true-switch time the tilted matrix is \(H=Q_\rho+\theta D\). On the equality / mismatch block decomposition apply the similarity \(S=\operatorname{diag}(I_{\rm eq},\rho^{-1/2}I_{\rm mis})\). Both cross-block couplings in \(S^{-1}HS\) are now order \(\sqrt\rho\), and its limiting matrix is block diagonal. Its two retained eigenvalues at the limit are zero, one from the equality PF mode and one from the mismatch Perron mode evaluated at \(\theta_*\). All complementary eigenvalues have real parts bounded below zero by a positive gap. On the two retained coordinates, the expansion is
\[
 \sqrt\rho\,K_t+O(\rho),\qquad
 K_t=\begin{pmatrix}0&a\\ b&vt\end{pmatrix}.
\]
For a direct justification, use the spectral projection enclosing just the two eigenvalues near zero after similarity. It differs from the unperturbed projection by \(O(\sqrt\rho)\) by the resolvent identity. The reduced matrix on its smoothly identified image has first-order term equal to the compression of the first-order perturbation. The complementary semigroup is negligible at \(\kappa\asymp\rho^{-1/2}\), even in the presence of stable Jordan blocks. Thus the two-mode semigroup converges to \(e^{TK_t}\).

The original stationary law gives mismatch mass \(O(\rho)\): the noiseless mismatch sector absorbs in bounded expected true-switch time, and the age since the last noise is exponential of rate \(\rho\). Its initial row after similarity is therefore asymptotically supported on equality, since the former mismatch mass gets multiplied by only \(\rho^{-1/2}\). The terminal all-ones vector after inverse similarity similarly tends to equality only. Thus the tilted normalizer tends to \((e^{TK_t})_{00}\), not to the full sum of matrix entries. Multiplying by \(e^{zY_{\kappa,\rho\kappa}}\) shifts \(\theta\) by \(z/\kappa\); its limiting effect is replacing \(t\) by \(t+z/T\). The exact limiting mgf is
\[
 \frac{(e^{T K_{t+z/T}})_{00}}{(e^{T K_t})_{00}} .
\]

At \(t=0\), expand the semigroup over off-diagonal transitions. To start and end at 0 there must be an even number \(2k\) of jumps, and their weight is \((ab)^k\) times the volume \(T^{2k}/(2k)!\). The ordered jump times are conditionally the order statistics of \(2k\) uniform points, giving \(2k+1\) exchangeable Dirichlet intervals. Exactly \(k\) intervals are spent in state 1 and \(k+1\) in state 0, hence the beta law. The diagonal weight \(e^{TvtU}\) gives the general case and the extra tilt \(z\) gives the mgf above.

The bridge uses the archive ideas behind [marked integral Jordan coupling](https://github.com/eliottcassidy2000/math/commit/963d05a65fab9af11f95789ef23949283aa1a576), [singular triangle-rail multiplicities](https://github.com/eliottcassidy2000/math/commit/434201296bf3efd0ea9cb7b881e65da720ca529c), and [binary run-window Markov words](https://github.com/eliottcassidy2000/math/commit/ad3ed2bb81623bf18f5294f2ea59d740e0a26696): the endpoint states remain part of the limit, even when the middle transfer has already reduced to two dimensions.

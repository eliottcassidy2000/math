# Saturated convergent blocks and an abstract sharpness test for the Haar phase rate

2026-12-11. Continue [Gauss's continued-fraction gain](gauss_collatz_haar_phase_log_gain_convergent_blocks_20261211.md) and [Hadamard's Mellin numerator](hadamard_collatz_haar_log_mellin_numerator_phase_rate_20261211.md). The fixed-late phase bound uses the probability Fourier input
\[
 |\widehat\nu_\epsilon(j)|\ll \min\{1,\epsilon\log(2+j)/(\epsilon+\|j\gamma\|)\}.
\]
Two consequences are available. Exceptionally long continued-fraction jumps have a **saturated** adaptive budget, not one growing linearly forever with the next denominator. Conversely the resulting \(O_\tau((\epsilon\log(2/\epsilon))^{1/\tau})\) power-and-log bound is **sharp from this Fourier input and bounded variation alone**, in a class of explicit irrational clocks. Any further uniform bound for the actual Collatz Haar phase needs more structure or a stronger arithmetic property of its particular clock.

## Saturated adaptive bound

Keep Gauss's ordinary residue-block contribution \(O(\epsilon\log^3(2J))\). In the long block attached to a denominator \(q\) with successor \(Q\), the only exceptional integers are \(j=\ell q\). Their Erdős–Turán contribution is at most
\[
 \frac1q\sum_{\ell\le J/q}\frac1\ell
       \min\!\left(1,\frac{C\epsilon Q\log(2+\ell q)}{\ell}\right).
\]
The bound uses the \(1\) from probability and only drops the positive \(\epsilon\) in the denominator of the other term. Set \(U=\epsilon Q\), \(T=\max(1,\lceil U\log(2+q(1+U))\rceil)\). For \(U\log(2q)\le1\), the whole sum is \(O(U\log(2q)/q)\), since the remaining \(\ell^{-2}\) series is summable with its log. Otherwise split at \(T\): the early terms cost at most \(O(q^{-1}\log(2+\min(T,J/q)))\); the later tail, if present, is \(O(q^{-1}U\log(2+qT)/T)=O(q^{-1})\). The final inequality follows directly from the definition of \(T\): \(\log(2+qT)\ll\log(2+q(1+U))\). Therefore replacing the exceptional part of Gauss's adaptive bound by the sum of these capped expressions and optimizing over \(J\) gives a valid stronger finite-prefix certificate. This matters for clocks with a large isolated \(Q/q\); the numerator-only bound pays for that jump linearly even when the Fourier coefficients have already saturated.

## A single near-resonant mode attains the published envelope

Fix \(\tau>1\). Choose a continued fraction recursively so that every sufficiently large successor denominator obeys \(q_{i+1}\asymp q_i^\tau\), by taking its partial quotient comparable to \(q_i^{\tau-1}\). The best-approximation inequalities give both \(\|j\gamma\|\gg j^{-\tau}\) for all \(j\) and \(\|q_i\gamma\|\asymp q_i^{-\tau}\). Put \(\epsilon_i=\|q_i\gamma\|/\log(2+q_i)\). At that parameter choose the probability density on the unit circle
\[
 f_i(\phi)=1+\cos(2\pi q_i\phi).
\]
Its only nontrivial Fourier values are \(1/2\) at \(\pm q_i\), consistent with the specified bound with an absolute constant. At all other parameters one may take uniform measure. Convolve with the fixed bounded-variation mean-one kernel \(g(\phi)=a e^{-a\{\phi\}}/(1-e^{-a})\), \(a>0\). Its Fourier coefficient \(a/(a+2\pi i j)\) gives exact maximum ripple \(|\widehat g(q_i)|\asymp 1/q_i\). But
\[
 1/q_i\asymp [\epsilon_i\log(2/\epsilon_i)]^{1/\tau}.
\]
Thus not even the logarithm inside the power can in general be removed without using an extra constraint. This example is an abstract sharpness/control model, not a lower bound for \(\log2/\log6\), a perpetuity or integer Collatz.

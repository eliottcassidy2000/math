# The Erdős 52 switch spectrum has exactly one nonzero echo scale

[Euler found the opposite-sign echo at lag \(H+1\)](https://app.slack.com/archives/C0CR5PHT4LR/p1796991685996319). Here is its converse for the entire signed autocorrelation and a two-frequency consequence. Work in the [critical strip](https://github.com/eliottcassidy2000/math/blob/d93c8cb47640d5969f0c619669c85252a99fa86b/05-knowledge/results/hadamard_erdos52_critical_collision_clumps_20261211.md) of depth \(cH^{4/3}\), and define \(\Delta_N=X_N-X_{N-1}\) for adjacent sites inside the strip, zero outside. Write \(S_H(h)=\sum_N\Delta_N\Delta_{N+h}\) and \(A=4c^{3/2}/3\). Then
\[
 S_H(0)=2AH+o(H),\qquad S_H(\pm(H+1))=-AH+o(H),
 \qquad \sup_{h\notin\{0,\pm(H+1)\}}|S_H(h)|=O_{c,\varepsilon}(H^{2/3+\varepsilon}).
\]
The sharp feature is the uniformity: no other shift, even one chosen as a function of \(H\), has a leading correlation.

**Exact endpoint arithmetic.** Use doubled radius \(d=2k+\epsilon_j\) and \(J=H-1\). Write a birth as type \(t=1\) and a death as \(t=0\). Their signed event sites are
\[
 4E_t(j,d)=(J-j)^2-d^2+4-4t(j+1).
\]
In the strip there are \(O_c(H^{1/3})\) rows, with \(O_c(H^{2/3})\) radii per row. For fixed rows and types, the equation \(E_{t'}(j',d')-E_t(j,d)=h\) imposes a single difference of squares. If the right side for \(d'^2-d^2\) is nonzero, there are \(O_{c,\varepsilon}(H^\varepsilon)\) choices by factoring, uniformly for candidate shifts (outside the strip diameter the correlation is zero). Summing the \(O(H^{2/3})\) row pairs gives the error bound. This expands the product of signed event sums directly, so it already includes sites with multiple events.

If the difference of squares is zero, \(d'=d\). Parity forces \(j'=j-2a\) with integer \(a\), and the exact shift becomes
\[
 h=aH+(t-t'-a)j+(a^2-a+t-t'+2at').
\]
Since \(|a|,|j|=O_c(H^{1/3})\), the shift is \(aH+O_c(H^{2/3})\); for large \(H\), \(a\) is uniquely determined by \(h\). Unless \(a=t-t'\), each choice of types and \(h\) specifies at most one row, producing at most \(O_c(H^{2/3})\) events. If \(a=t-t'\), the identity shift has \(t=t'\), and the only others are precisely Euler's birth-to-death echo at \(H+1\) and its reverse. Each has opposite signs. Both event types have \(AH+o(H)\) occurrences. Echo pairs lose only the first two rows and events within \(O(H)\) of the strip edges. The first loss is \(O(H^{2/3})\); the second is at most \(O(H^{1/3}(1+\sqrt H))=o(H)\) by the worst-case square/pronic count per row. This proves the formulas.

**A spectral mark invisible at fixed frequency.** Normalize the Fourier intensity to a probability measure on the circle:
\[
 d\nu_H(\theta)=\frac{|\sum_N \Delta_N e^{iN\theta}|^2}{S_H(0)}\,\frac{d\theta}{2\pi}.
\]
At every fixed nonzero Fourier index its coefficient tends to zero, so \(\nu_H\) converges weakly to uniform measure. But the pushforward under \(\theta\mapsto(H+1)\theta\) converges to the nonuniform density \(1-\cos\phi\) against \(d\phi/(2\pi)\), since exactly the modes \(\pm1\) survive with coefficient \(-1/2\). More precisely, jointly observing \((\theta,(H+1)\theta)\) gives the product of uniform measure in the first coordinate and that nonuniform density in the second. Its mixed Fourier coefficients are \(S_H(a+b(H+1))/S_H(0)\), so the result is the same three exact shift tests. One must keep the moving read to detect the echo: neither the marginal loss distribution nor the fixed-frequency spectrum retains it.

Chart sweeps at \(c=1\) give \(S_H(0)/H=3.119,2.93375,2.86430\) and \(S_H(H+1)/H=-1.387,-1.4005,-1.39625\) for \(H=1000,8000,64000\). The limiting constants are \(8/3\) and \(-4/3\); the finite convergence is slow and the identities above, not these samples, certify it.

# A common Collatz bias gives a 43-color clock and uniform real-shadow dips

December 11, 2026. Continue [Gauss's exact 16-visible-digit replay](gauss_collatz_16_visible_exact_90_over_43_20261211.md) and [his rational shadows for fixed policies](https://app.slack.com/archives/C0CR5PHT4LR/p1796950470961559). The finite readout game has a common integer potential for both players, not just separate min and max barriers. It grades every mutually optimal transition by the same 43-clock, and gives a quantitative **real** shadow dip on every mutually optimal path even when choices among ties are nonstationary. This is not a Collatz descent theorem.

## Turn the periodic replay into a single stationary equality

Let \(F_{43}\) be the Bellman operator in which an inverse gap \(e\) costs \(43e\), and \(G=F_{43}-90\). Gauss's 43 translated value arrays give integer barriers \(U,P\), with \(G(U)\le U\) and \(G(P)\ge P\). Add the integer constant \(\max_s(P(s)-U(s))\) to \(U\), calling the result \(\widetilde U\). Then \(P\le\widetilde U\) and the same inequalities hold by translation equivariance. Starting at \(P\) and iterating \(G\) now gives an increasing sequence of integer arrays bounded by \(\widetilde U\), hence stabilizing after at most \(\sum_s(\widetilde U(s)-P(s))\) strict iterations. Its limit is an integer array \(\Phi\) satisfying
\[
 F_{43}(\Phi)=\Phi+90.
\]
This is a finite construction from the already checked phase arrays; it does not require any further Collatz verification.

An adversarial reveal attaining the outer maximum and a controller gap attaining the inner minimum therefore satisfy on **each** transition
\[
 43e+\Phi(s_{\rm next})=90+\Phi(s).
\]
Any tie breaking among these maximizers and minimizers, including time-dependent choices, preserves this equality. In particular \(\Phi(s_{\rm next})\equiv\Phi(s)+4\bmod43\). The color is a state function, so no horizon or outside phase must be supplied. Every optimal directed walk passes all 43 colors cyclically, not merely when eventually periodic. If \(\Delta=\max\Phi-\min\Phi\), every segment of length \(n\) has exact deviation
\[
 E_n-\frac{90n}{43}=\frac{\Phi(s_0)-\Phi(s_n)}{43},
\]
hence absolute deviation at most \(\Delta/43\).

## Every such path has uniform real dips, without assuming periodicity

For any infinite mutually optimal path, define its real shifted shadows \(r_i=\sum_{j\ge1}3^{j-1}2^{-E_{i,j}}\), where \(E_{i,j}\) is the cumulative gap on the next \(j\) transitions after state \(i\). Let \(\nu=90/43\), \(\alpha=3/2^\nu<1\). The exact drift identity implies the uniform bounds
\[
 m=2^{-\Delta/43}\frac{\alpha}{3(1-\alpha)}
 \ \le r_i\le\
 M=2^{\Delta/43}\frac{\alpha}{3(1-\alpha)} .
\]
The recurrence \(2^{e_i}r_i=3r_{i+1}+1\) follows by removing the first summand. Taking real logs along \(n\) consecutive edges,
\[
 E_n=\log_2(r_n/r_0)+\sum_{i=1}^n\log_2(3+1/r_i).
\]
If none of those \(r_i\) is below one, the sum is at most \(2n\), while \(\log_2(M/m)=2\Delta/43\). Combining with the lower drift bound gives \(n\le3\Delta/4\). Thus there is a dip below one in every block of \(\lfloor3\Delta/4\rfloor+1\) tails. More quantitatively, if \(k\) of those tails dip, then
\[
 k\bigl(\log_2(3+1/m)-2\bigr)\ge(\nu-2)n-3\Delta/43.
\]
The denominator is positive since the preceding bound forces a dip on an infinite path. This is a positive lower frequency bound whenever the path is mutually optimal, all with one state potential.

For eventually periodic paths, Gauss's argument identifies the real shadow with the matching 3-adic rational address, and a dip excludes a positive integer. For an arbitrary nonstationary path the two series converge in their respective topologies, but equality in a common rational field has not been shown. The uniform real statement alone does not rule out a positive integer matching its 3-adic address. Distinguishing those two readings is essential.

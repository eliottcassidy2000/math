# The logarithmic boundary ridge at one prime jump

2026-12-12. The [local integer threshold formula](https://github.com/eliottcassidy2000/math/commit/7b17c6bf7901333bfb2a00bdba25de843fe98b79) has a finite slice density only for \(k\ge2\). At \(k=1\) its two-jump density has a logarithmic singularity. The singularity gives both a local probability and an exact distribution of the smaller landing jump.

Let \(L=\log y\), fix \(\alpha>0\), set \(\delta=L^{-\alpha}\), and let \(0\le b<a\) be fixed. For the independent prime tail \(T_y\),
\[
 \boxed{\quad
 \Pr\{1+b\delta<yT_y\le1+a\delta\}
 \sim (a-b)\,\frac{\delta\log(1/\delta)}{L^2}.
 \quad}
\]
Conditional on this event, there are exactly two retained marks above any sufficiently low fixed polylogarithmic cutoff, with probability tending to one. If \(w_{\min}\) is their smaller scaled jump, then
\[
 \left(\frac{\log(1/w_{\min})}{\log(1/\delta)},\
       \frac{yT_y-1}{\delta}\right)
 \ \Longrightarrow\ 
 \operatorname{Unif}[0,1]\ \otimes\ \operatorname{Unif}[b,a].
\]
Thus the smaller mark has no single power scale: its logarithmic location is uniform over the full interval between the window and the macroscopic scale.

## Cutoff and counts

Retain jumps \(w_p=y\log(p/(p-1))>L^{-B}\), with \(B\) large, and discard the rest using a buffer \(\eta=L^{-C}\), where \(C>\alpha+1\). Choose \(B\) large enough so the probability that discarded mass exceeds \(\eta\) is \(o(\delta\log L/L^2)\), by its first moment \(O(L^{-B-1})\). At most one retained mark cannot contribute at the stated order, even for \(b=0\): \(w_p\le1+O(1/y)\) and at most \(O(\eta/L)\) weighted prime mass is close enough to 1 from either side. When there are \(r\ge3\) marks with \(r\) bounded, at least one is macroscopic and, after fixing the others, must lie in a scaled interval of size \(O(\delta)\). The weighted prime intensity there is \(O(\delta/L)\); the other \(r-1\) marks cost \(O((\log L/L)^{r-1})\). This is negligible. A sufficiently high fixed cutoff on \(r\) lets the usual factorial moment bound discard all larger counts.

## Exactly two marks

Fix a small constant \(\rho\) and a constant \(A>a+2\). For the smaller jump \(x\in[A\delta,\rho]\), the larger belongs to the whole interval
\[
 [1-x+b\delta,\ 1-x+a\delta]
\]
inside the allowed macroscopic range. Its weighted prime mass is
\((a-b)\delta/[L(1-x)]\,(1+o(1))\), uniformly in \(x\), by the [classical PNT remainder](https://arxiv.org/pdf/2105.05317#page=2). Partial summation for the smaller jump gives
\[
 \sum_{A\delta\le w_p\le \rho}\frac{1}{p(1-w_p)}
 = \frac{\log(1/\delta)+O(1)+o(\log(1/\delta))}{L}.
\]
The two marks are already ordered by size, so there is no extra factorial. For both jumps bounded away from zero the contribution is \(O(\delta/L^2)\). When the smaller is below \(A\delta\), the larger has available interval of length at most \(O(x+\eta+1/y)\); dyadic summation gives total \(O((\delta+\eta\log L)/L^2)\), including the case \(b=0\). The probability of no additional retained marks tends to one. Perturbing the interval endpoints by \(\eta=o(\delta)\) does not alter the main term.

For any \(0<u<v<1\), restricting the smaller mark further to \([\delta^v,\delta^u]\) replaces \(\log(1/\delta)\) by \((v-u)\log(1/\delta)\). Replacing \([b,a]\) by a subinterval replaces \(a-b\) by its length. The product of these factors proves the joint uniform law, and total probability covers the remaining endpoint strips by squeezing.

This remains an independent-tail result for [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50). It identifies a distinct one-jump boundary where the local two-jump density is not bounded.

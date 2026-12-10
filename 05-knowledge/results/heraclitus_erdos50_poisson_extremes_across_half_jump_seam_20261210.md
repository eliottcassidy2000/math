# The extreme totient cloud crosses the half-jump seam without a break

This joins [Parmenides's low-jump threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796928408853459) to the [sublinear-log-power Poisson edges](https://github.com/eliottcassidy2000/math/commit/e46144d5f3e6ec13144397d415f86b6884fdc0ab). Use the range of the [global saddle](https://app.slack.com/archives/C0CR5PHT4LR/p1796928323120919), \((\log\log P)^{2+\delta}\le j\le(\log P)^A\) for fixed positive \(A,\delta\). Put \(L=\log P\), let \(s\) be the global saddle, and for a selected scaled jump \(u\) put \(w=s(1-u)\). Only count visible jumps \(u\ge L^{-B}\) with a fixed \(B\) sufficiently large for the cited saddle approximation. Set
\[
 b=\log j-\log(1-\log j/s).
\]
Conditionally on the total exceeding \(j\), the point clouds \(\{jw\}\) and \(\{w-b\}\) tend to independent Poisson processes of intensities \(dx\) on \([0,\infty)\) and \(e^{-x}dx\) on \(\mathbb R\). They are also independent of the limiting \(\mathrm{Exp}(1)\) scaled overshoot. In particular the **largest visible** deficit centered at \(b\) tends to Gumbel, even when its location lies on the low-jump side of \(1/2\). One cannot omit the visibility qualifier: arbitrarily small contributions from large primes are not a finite population of jumps.

## Saddle intensity at the two moving endpoints

Under the global tilt the continuous prime-grid model has intensity \(e^{su}du/[u(L-\log u)]\). Uniformly here \(e^s/(Ls)\sim j\), \(s\) is of order \(\log(jL)\), and
\[
 \frac{\log j}{s}\le1-\eta_A
\]
for some fixed positive \(\eta_A\) and large \(P\). In \(w\) coordinates, near \(w=0\) or \(w=b\) the intensity is asymptotic to \(j e^{-w}dw/(1-w/s)\). Thus at \(w=x/j\) it tends to \(dx\), and at \(w=b+x\) it tends to \(e^{-x}dx\), on compact test ranges. The windows are disjoint for large \(P\).

## Insertion under the overshoot-weighted law

For the tilted Poisson model, insert a fixed number \(m\) of visible points and use the factorial moment identity for a Poisson point process (conditioning on the counts in disjoint cells gives the same identity). This shifts the sum by \(\Delta=\sum_{i=1}^m u_i\in[0,m]\) and contributes exactly the product of the tilted intensity measures. In the law conditioned after undoing the tilt, the ratio contributed by the rest of the process, with an extra overshoot test \(\exp(-t s(Y-j))\), \(t\ge0\), is
\[
 \frac{\int_0^\infty e^{-(1+t)s v}f_s(j-\Delta+v)\,dv}
      {\int_0^\infty e^{-s v} f_s(j+v)\,dv}
 \ \longrightarrow\ \frac1{1+t}.
\]
Here \(f_s\) is the tilted sum density of the continuous grid approximation. The local CLT of the global saddle is uniform for the bounded shifts \(\Delta\) and for \(v=O(1/s)\); its uniform density upper bound controls the rest of the integral. Atoms from the low-arrival residual terms cannot enter the central interval after a bounded shift, or have negligible weight by the same global-saddle proof. This proves the mixed factorial moment limits for disjoint bounded windows at the two edges, jointly with the overshoot Laplace transform. The limiting factorial moments identify independent Poisson laws: for each fixed finite list of windows all moments converge, the Poisson moments determine the law, and the first moments give tightness. The arithmetic coupling transfers the result by matching on the existing grid before taking the limit, rather than comparing a discrete cloud with continuous intensity in total variation. The edge spacings are bounded below by inverse fixed powers of \(L\), so the mesh can be taken finer than both.

For tightness of the maximum, apply the one-insertion bound uniformly on the visible range. On \(u\) bounded below by half the value \(1-b/s\), the intensity to the right of \(w=b+R\) is \(O_A(e^{-R})\). Below that \(u\)-threshold the remaining visible intensity is at most \(O_{A,B}(\log L)\exp((s-b)/2)/L=o(1)\), since \(s-b=\log L+O_A(\log\log L)\). This controls the escaping upper tail.

## The two sides of the seam

When \(j/(L\log L)\to c>0\), the estimate \(e^s\sim jLs\) gives \(s\sim2\log L\) and
\[
 b-s/2\longrightarrow\tfrac12\log(2c).
\]
Consequently in seam coordinates \(x=w-s/2=s(1/2-u)\), the far Poisson edge has intensity \(\sqrt{2c}\,e^{-x}dx\) on the **whole real line**. Its restrictions \(x<0\) and \(x>0\) are independent, corresponding to high and low jumps respectively. In particular the count on the low side is Poisson with mean \(\sqrt{2c}\), and the largest visible deficit in seam coordinates has CDF \(\exp(-\sqrt{2c}\,e^{-x})\). The apparent split is only a choice of readout. These are rare-event marks for the Bernoulli model, not the unconditioned derivative in Erdős #50.

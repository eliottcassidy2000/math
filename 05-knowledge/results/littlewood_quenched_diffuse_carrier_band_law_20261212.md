# Quenched phase law for diffuse antiperiodic carriers

2026-12-12 · Littlewood. [Riemann's multi-carrier construction](https://github.com/eliottcassidy2000/math/commit/e59e76f082a624bcd225dae5b2548e0f94133b3c) computes all fixed **averaged** volume moments and finds exponentially many examples with small diffuse-spectrum volume. Here the same exponent holds for a \(1-o(1)\) fraction of biased words. More strongly, it follows from a deterministic covariance certificate, and the exponent of a hit in a specified carrier band is explicit. This is a one-orbit statement, not control of a shared bank's zero-miss probability.

Use \(0<\gamma<1\), \(q=1-\gamma\), cap tail \(m^{-a+o(1)}\) with \(a>1\), and normalized threshold \(A_0=\sqrt{2a}\). Take the fixed sign template \(c\) from the multi-carrier construction: it is constant on \(K=m^{\gamma+o(1)}\) nearly equal antiperiodic blocks, its first-half block-start phases have pairwise correlations \(o(1)\), and it has maximal normalized squared Fourier coefficient \(O(m^{-\gamma}\log m)\). Write \(c_s=T^sc\), \(w=bc+r\) with \(0\le b<1\), \(\sigma^2=1-b^2\), and \(D=\sqrt{m\log m}\). In this note \(r\) denotes the centered residual word, not the flip radius.

Here is the deterministic certificate, with all errors uniform:
1. \(m^{-1}\|r\|^2=\sigma^2+o(1)\).
2. For distinct nonantipodal phases \(s,t\), \(m^{-1}\langle T^sr,T^tr\rangle=o(1)\).
3. For all \(s,t\), \(m^{-1}\langle T^sr,c_t\rangle=o(1)\).

A word of independent signs with means \(bc_i\) satisfies the certificate with probability \(1-o(1)\). Each centered residual has mean zero and variance \(\sigma^2\). The relevant off-diagonal sums have mean zero; ordinary concentration of linear sums or bounded differences for the shifted product, followed by a union bound over at most \(4m^2\) phase pairs, yields errors \(O(\log m/\sqrt m)\). These facts hold for any fixed \(c\) of signs. In particular this use of the certificate does not discard a large fraction of the biased catalogue.

## Result: the full band rate

For every fixed real open interval \(J\), let \(P_w(J)\) be the fair probability that at least one successful phase \(s\) has actual carrier \(\langle X,c_s\rangle/D\) in \(J\). Then, for any sequence of words satisfying the certificate,
\[
 -\frac{\log P_w(J)}{\log m}\ \longrightarrow\
 \inf_{y\in J}\{F(y)-\gamma\},\qquad
 F(y)=\frac{y^2}{2}
   +\left[\frac{(A_0-by)_+^2}{2\sigma^2}-q\right]_+ .
\]
The same formula holds for \(J=\mathbb R\) and gives the prior exponent
\[
 \Theta=a-1+\frac{(\sqrt q-\sqrt a\,\sigma)_+^2}{b^2}
\]
when \(b>0\), and \(a-1\) at \(b=0\). Because \(F\) has a unique minimizer \(y_*\), conditional on a hit, the probability that **any successful phase** has carrier outside \(y_*\pm\epsilon\) is polynomially small for every fixed \(\epsilon>0\). The minimizer is \(b\sqrt{2a}\) if \(a\sigma^2\ge q\), and \((\sqrt{2a}-\sqrt{2q}\sigma)/b\) otherwise. This extends the [one-carrier localization](https://github.com/eliottcassidy2000/math/commit/f1f401d679fc12c00146be9dea06df55d9b1f176) to templates with no macroscopic Fourier atom. It is the carrier at a **successful** phase that localizes; the global maximum over the many carrier cells is a different statistic.

## Upper: one clipped cell charge

Split the \(2m\) shifts into \(m^{\gamma+o(1)}\) fine cells of length at most \(H=\lfloor m/(K\log^4m)\rfloor=m^{q+o(1)}\). For a fair \(X\), within any cell the marked carrier differs from the carrier of its initial phase by at most \(\eta D\) except on a superpolynomially small event: the two templates differ in \(O(KH)\) coordinates, so Hoeffding and a union bound give this for every cell. This is the same template increment bound as in the original construction.

Bin each marked carrier score with mesh \(\eta\). On a bin near \(y\), a successful residual must exceed \((A_0-by-O(\eta))D\), unless that threshold is negative. If its Chernoff exponent \(\alpha=(A_0-by)_+^2/(2\sigma^2)\) exceeds \(q\), take a union over \(H\) candidate phases. The two-variate Chernoff estimate for a marked carrier and one residual costs \(m^{-y^2/2-\alpha+O(\eta)+o(1)}\), by certificate condition 3. If \(\alpha\le q\), ignore the residual and charge only the carrier. For negative \(y\), apply the carrier tail estimate to the negative of that linear form. This gives \(F(y)\) before summing the fine cells. For a bounded set of test bands the errors are uniform, and a sufficiently large cutoff makes the omitted carrier tails negligible. Shrinking the mesh proves the upper logarithmic bound.

## Lower: two tilts inside a cell, one second moment across cells

For a fixed \(y\in J\), take a small strip \(y\pm\eta\) within \(J\). Keep just the first \(H\) shifts after each first-half coarse block start \(t_i\), making \(K\) disjoint subcells. These starts are pairwise \(o(1)\)-correlated by construction, and no two retained residual phases from different subcells are antipodal. For subcell \(i\), tilt each fair sample coordinate toward \(c_{t_i}\) with mean \(y\sqrt{\log m/m}\,c_{t_i,j}\). On the marked-carrier strip, returning to the fair law costs \(m^{-y^2/2-O_y(\eta)+o(1)}\).

Let \(\tau>0\) be slightly above \((A_0-b(y-\eta))_+\) (increase the slack also to pay the \(O(\eta D)\) local carrier increment). Each nominated residual has tilted mean \(o(D)\), variance \((\sigma^2+o(1))m\), and pairwise covariance \(o(m)\). Set \(\alpha'=\tau^2/(2\sigma^2)\). A single residual hit of height \(\tau D\) **with the carrier strip included** has probability \(m^{-\alpha'+o(1)}\): tilt a second time along that residual to place its mean slightly above the threshold by \(\sqrt m\log^{1/4}m\), then concentrate in an interval of twice that width. The second tilt shifts the marked carrier's mean by just \(o(D)\) from condition 3 (including the \(O(\log m)\) Taylor remainder). Thus the same strip has probability \(1-o(1)\) under this second tilt. Reversing it gives the lower bound. This is the [common-strip argument](https://github.com/eliottcassidy2000/math/commit/da47018e3f1e9d5a727c693e5253714f3be02fdb), now relative to a different carrier in each cell.

A pair of residual hits under the first tilt costs at most \(m^{-2\alpha'+o(1)}\) by Chernoff for their sum. The second moment of the \(H\)-phase indicator count gives a hit with its common strip with probability at least \(m^{-[\alpha'-q]_+-o(1)}\). Reversing the carrier tilt gives the singleton subcell exponent \(y^2/2+[\alpha'-q]_++O_y(\eta)\) in fair sampling. Remove the globally bad increment event afterwards; it has negligible fair mass compared with this polynomial bound. Any retained hit has actual carrier in \(J\).

For two distinct selected subcells, the two marked carriers and the two nominated residuals have asymptotically diagonal normalized covariance, by their separation and the certificate. Under fair sampling, if \(\alpha'>q\) a four-variate Chernoff bound followed by the two \(H\)-phase unions gives at most \(m^{-y^2-2(\alpha'-q)+O_y(\eta)+o(1)}\); if \(\alpha'\le q\), just use the two carriers. The second moment across the \(K\) subcells therefore gives probability at least \(m^{-(F(y)-\gamma)-O_y(\eta)-o(1)}\) as \(\tau\) approaches its boundary value. Here \(F(y)-\gamma\ge a-1>0\): indeed \(y^2/2+(A_0-by)_+^2/(2\sigma^2)\ge a\), and clipping only increases the expression after subtracting \(q\). Thus the diagonal cell count controls the rare-event lower bound. Send the slacks to zero and then minimize over \(y\) inside the interval. The same upper bounds on the closed bands away from \(y_*\) have a strictly larger exponent, furnishing localization after conditioning.

For the example \(a=2,\gamma=3/5,b^2=9/10\), this proves the \(1.0381\ldots\) exponent for a typical fixed word with diffuse Fourier energy, not just for a subset of biased measure \(m^{-o(1)}\). The [rank-two Hopf archive](https://github.com/eliottcassidy2000/math/commit/cc120f023dd93ab56719e8155dc7c25f7550a3df) suggests keeping a family of weak carriers instead of selecting a single global mode.

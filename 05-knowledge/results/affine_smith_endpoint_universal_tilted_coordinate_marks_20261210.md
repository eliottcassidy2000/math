# A single tail-rank mark works on both sides of the Smith cap crossover

December 10, 2026. Euler's marked simplex law resolves individual coordinates at the crossover \(d/s-\log d\to c\). A change of coordinate gives one mark for **every** \(1\le s=o(d)\), including the regime in which clipping costs a vanishing fraction of the raw simplex. It also shows what physical scale replaces the ordinary maximum once the coordinates press against the cap.

## Statement and the three scales

Retain the notation of the [endpoint Smith repair law](affine_smith_endpoint_simplex_cap_crossover_20261210.md). At one active site, let \(U_j\in[0,1]\) be its \(d\) normalized coordinate deficiencies, and write \(S=\sum_j U_j<s\). Let \(\lambda>0\) solve \(\lambda s/d=1-\lambda/(e^\lambda-1)\). Record
\[
 B=\lambda(s-S),\qquad
 W_j=d\,\frac{e^{-\lambda U_j}-e^{-\lambda}}{1-e^{-\lambda}}.
\]
Conditionally on a hit, \((\sum_j\delta_{W_j},B)\) converges to a unit-rate Poisson point process on \([0,\infty)\) and an independent \(\operatorname{Exp}(1)\). This holds also for the actual cyclic discrete grades whenever \(tV_d(s)\to a\in(0,\infty)\).

Put \(A=d e^{-\lambda}\). The same marks give the following coordinate geometry.

* \(A\to0\): the process of \(\lambda U_j-\log d\) converges to the usual extremal Poisson intensity \(e^{-x}dx\).
* \(A\to a_0\in(0,\infty)\): the same process converges to \(e^{-x}dx\) restricted to \(x\le -\log a_0\). In particular, when \(d/s-\log d\to c\), one has \(\lambda=d/s+o(1)\) and \(a_0=e^{-c}\), reproducing Euler's clipped law.
* \(A\to\infty\): instead use \(A\lambda(1-U_j)\). These cap distances form a unit-rate Poisson process, so the closest coordinate sits at distance of order \(1/(A\lambda)\) from 1, with an exponential limit in those units.

Indeed \(\lambda U_j-\log d=-\log(A+(1-e^{-\lambda})W_j)\), while \(A\lambda(1-U_j)=A\log(1+(1-e^{-\lambda})W_j/A)\). The slack mark is independent in each case.

## Why conditioning on the sum does not distort small tail ranks

First take independent continuous uniforms \(U_j\) and write \(Y_j=\lambda U_j\). Under the exponential tilt the \(Y_j\) become independent rate-one exponentials truncated at \(\lambda\). Their individual tail ranks \(W_j\) are exactly uniform on \([0,d]\). Write \(m_\lambda=\lambda s/d\), and let \(f_n\) denote the density of \(n\) centered tilted variables \(Y_j-m_\lambda\). For bounded continuous \(g\) on \([0,\infty)\) and fixed \(k\) chosen coordinates, undoing the tilt at the event \(S<s\) gives the conditional weight
\[
 \frac{\int_0^\infty g(b)e^{-b} f_{d-k}\big(-b-\sum_{j=1}^k(Y_j-m_\lambda)\big)\,db}
      {\int_0^\infty e^{-b}f_d(-b)\,db}.
\]
The density argument from the [stable endpoint intensity](affine_smith_endpoint_simplex_cap_crossover_20261210.md#computing-the-endpoint-intensity-and-the-one-step-collapse) gives a uniform \(O(d^{-1/2})\) bound and the Gaussian central density asymptotic at offsets \(o(\sqrt d)\). The latter follows in the same rescaled Fourier inversion, as an offset \(o(\sqrt d)\) produces a factor tending to one; the integrable Gaussian bound is unchanged. Thus the weight above is bounded independently of all chosen coordinates. If their prescribed tail ranks \(W_j=w_j\) are fixed and strictly positive, then \(Y_j=-\log(e^{-\lambda}+(1-e^{-\lambda})w_j/d)=O(\log d)\). Consequently the conditional weight tends to \(\int_0^\infty g(b)e^{-b}db\), irrespective of the \(w_j\).

Integrate over products of bounded tail-rank intervals. Under the tilted law the integration measure is \(d^{-k}\prod dw_j\). Multiplying by \((d)_k\) and applying domination gives the mixed factorial moment limits of independent Poisson counts on disjoint intervals and the exponential slack. The bounded conditional weights also bound every fixed-order factorial moment, which gives uniform integrability at lower orders. Tightness follows from first moments; the limiting mixed moments determine the Poisson law (or use alternating factorial bounds for its generating function). This proves the continuum assertion, allowing intervals touching zero because the point \(w_j=0\) has measure zero.

For the actual grades, truncate to \(L=\lceil 5\log_p d\rceil\) digits and fill independently with continuous digits at a fixed site. The total error in \(S\) is \(O(dp^{-L})\); the relative volume of the boundary layer is \(o(1)\) by simplex scaling. On the common hit, the error in \(B\) is \(O(\lambda dp^{-L})\), and the worst single-coordinate error in the \(W_j\)'s is \(O(d\lambda p^{-L})\), both \(o(1)\) since \(\lambda\le d/s\le d\). It suffices to compare interval counts on either side of each endpoint using slightly enlarged intervals. The continuum limit has no fixed atoms. This transfers the conditional marked law to the actual grades and to the truncated grades.

## Around the circle

At intensity \(tV_d(s)\to a\), the hit positions \(i/t\) on the circle, carrying the marks just described, converge to a Poisson process of intensity \(a\) on the unit circle, with independent copies of the coordinate-cloud and slack marks. Use the same independent d-squared blocks as in the endpoint repair proof. Multiple hits in a retained block and any hit in gaps have probability \(o(1)\) in aggregate, by the fresh-digit estimate. For any location interval and any bounded continuous mark test, the summed expected block contributions tend to \(a\) times interval length times the one-site limit. The independent block generating functions then give the marked Poisson limit; it suffices first to use partitions of the circle into finitely many intervals, whose endpoint counts vanish. Returning to the actual grades changes hit indicators with probability \(o(1)\), and changes marks on bounded readings by the deterministic errors just estimated and the continuity of the limiting interval counts.

Gauss's [reserved-block residue argument](artin_carry_extremes_uniform_fixed_subfield_residue_20261210.md) applies to these truncated **marks** as well as the indicators: all marked readings outside the discarded windows are functions of the same retained digits. In particular the full marked limit is unchanged conditional on any individual fixed subfield residue. This is a different operation from the cap clipping: the residue can be isolated in a small disjoint digit block, while the cap must remain part of each site's extreme-coordinate chart.

# One series test for all logarithmic Farey ceiling gauges

December 10, 2026. The [two-threshold cover](affine_smith_farey_ceiling_second_log_gauge_20261210.md) and Shannon's next-log terminal rescue fit in a single backward cover recursion. It removes the need to invent a separate fallback at each iterated logarithm.

Let \(E=C_p((0,1)\setminus\mathbb Q)\) be the irrational mechanical ceiling set in one unit slope band. Let \(\varphi:[1,\infty)\to[1,\infty)\) be nondecreasing and doubling: \(\varphi(2x)\le D\varphi(x)\). Use the gauge, up to an equivalent monotone version if necessary,
\[
 h_\varphi(r)=
 \frac{\varphi(\log\log(1/r))}{(\log(1/r))^2}\qquad(r\downarrow0).
\]
Then
\[
 \boxed{\quad
 \mathcal H^{h_\varphi}(E)=
 \begin{cases}
 0,&\displaystyle\sum_{j\ge1}\frac{1}{\varphi(j)}=\infty,\\
 \infty,&\displaystyle\sum_{j\ge1}\frac{1}{\varphi(j)}<\infty .
 \end{cases}\quad}
\]
This also holds for the union of the unit bands and with their countable plateau endpoints included. For example \(\varphi(j)=j\log j\cdots\log^{(m-1)}j\,(\log^{(m)}j)^\alpha\) has the threshold \(\alpha=1\), with zero at equality, for every fixed \(m\). Only eventual values of \(\varphi\) matter. Doubling gives polynomial growth and makes all constant rescalings of its argument equivalent; these facts also ensure the displayed small-radius function is comparable to its monotone envelope.

## A single continued-fraction exit costs the square of its mass fraction

Use the [Farey metric and uniform conditional digit tail](affine_smith_farey_ceiling_second_log_gauge_20261210.md#the-two-farey-costs). In a depth-\(j\) continued-fraction cylinder \(I\), let its convergent denominator be \(q\), and previous denominator \(q_-\le q\). The tail \(a_{j+1}\ge T\) is one Farey interval, with endpoints of denominators \(q\) and \(Tq+q_-\). In the complete-tail coordinate it is exactly \(0<y\le1/T\). Its Lebesgue mass within \(I\) is between \(c|I|/T\) and \(C|I|/T\). Its image lies in an interval of diameter \(O_p(p^{-(T+1)q-q_-})\). Thus its gauge cost is at most
\[
 C|I|\,\frac{\varphi(\log((T+1)q+q_-))}{T^2},
\]
using \(|I|\asymp q^{-2}\). An ordinary cover of the image of \(I\) costs at most \(C|I|\varphi(\log(2q))\).

Call a depth-\(j\) cylinder fast if \(\log q>Kj\). By the same conditional moment bound as above, for \(K\) sufficiently large \(\mathbb E q_j^\theta\le K_0^j\) implies that the total image cost of all fast cylinders at depths \(j\ge J\) is \(O(e^{-cJ})\): use polynomial growth of \(\varphi(\log(2q))\) and exponential Markov with a smaller exponent. Cover these once and ignore them in the recursion. On all other cylinders, the ordinary cost is at most \(C_0|I|\varphi(j)\). Given a fixed target \(\eta>0\) and sufficiently large \(J=J(\eta)\), any stop with \(T\ll \varphi(j)/\eta\) has the square-tail cost \(C_1|I|\varphi(j)/T^2\); indeed \(\log(2(T+1)q)\le C_K j\) and doubling absorbs the constant. The constants \(C_0,C_1\) may be taken independent of \(\eta\).

## Divergence: solve the cover cost backward

Work from depth \(M\) backward until depth \(J\). Let \(u_j\) be a uniform upper bound on the cover cost per unit *original cylinder length* inside each nonfast depth-\(j\) cylinder, leaving already-covered fast descendants out. Start with \(u_M=C_0\varphi(M)\). Suppose \(v=u_{j+1}\ge\eta\). We always maintain \(v\le C_0\varphi(j+1)\). Choose the integer
\[
 T=\left\lceil A\,\frac{\varphi(j)}{v}\right\rceil ,
\]
with a large fixed \(A\). Since \(\varphi(j+1)\le D\varphi(j)\), take \(A>C_0D\), so \(T\ge2\) and \(v/(2A\varphi(j))\le 1/T\le v/(A\varphi(j))\). Cover the tail \(a_{j+1}\ge T\) as one interval. Cover the surviving children individually using \(v\); their total length is at most \((1-c/T)|I|\), regardless of which children were fast. This gives the admissible one-step cost
\[
 u_j\le \min\!\left\{C_0\varphi(j),\
       v(1-c/T)+C_1\varphi(j)/T^2\right\}
 \le v-c_2\,\frac{v^2}{\varphi(j)}
\]
for \(A\) large enough and some fixed \(c_2>0\). Choose the explicit positive upper bound from the minimum for the recursion. While it has not reached \(\eta\), its reciprocal increases by at least \(c_2/\varphi(j)\) in each backward step. If the series diverges, for \(M\) large it must reach \(\eta\) at some depth \(j\ge J\). There is no need to build the recursion at earlier depths: start with *all* nonfast depth-\(j\) cylinders, whose lengths sum to at most 1, and use that depth's cover. Including the fast cylinders the total cost is at most \(\eta+O(e^{-cJ})\). Every interval used has diameter tending uniformly to zero as \(J\to\infty\), since convergent denominators grow at least as fast as Fibonacci numbers. This proves vanishing measure. In particular the dynamic cover works at arbitrarily slow divergence, where a single stopping threshold would leave too large a terminal bill.

## Convergence: arbitrarily small mass-to-gauge ratios

Fix any \(\eta>0\). If the series converges, the upper conditional digit tail lets us choose \(J\) so large that \(a_j\le \eta\varphi(j)\) for *every* \(j\ge J\) on a set of Lebesgue measure at least \(3/4\). Enforce a finite bound on all earlier digits as well, increasing the finite bound until the set still has measure at least \(1/2\). Push its restricted Lebesgue measure to \(E\).

At a sufficiently fine Farey order \(N\), uniformly over the selected slopes, the two endpoint denominators \(b,d\) have ratio at most \(C\eta\varphi(\log N)\). Indeed their ratio is bounded by \(1+\max(a_j,a_{j+1})\) for the relevant convergent and semiconvergent at index \(j=O(\log N)\), as in the [preceding lower gauge proof](affine_smith_farey_ceiling_second_log_gauge_20261210.md#infinite-measure-for-alpha1). The index is uniformly beyond the finite early-digit cutoff when \(N\) is large enough, and the added \(1\) is absorbed because convergence forces \(\varphi(j)\to\infty\). Now \(b+d>N\), so this interval has slope length at most \(C\eta\varphi(\log N)/N^2\).

A ceiling interval of length \(r\) can meet only one such Farey cell at order \(N=\lfloor\tfrac12\log_p(1/r)\rfloor\), by the lower Farey metric bound. It therefore has pushed mass at most \(C\eta h_\varphi(r)\) once \(r\) is small enough (the threshold may depend on \(\eta\), but \(C\) does not). Summing over any sufficiently fine cover yields \(\mathcal H^{h_\varphi}(E)\ge 1/(2C\eta)\). Sending \(\eta\) to zero proves infinity.

This is a cover-versus-mass dichotomy, not a statement about one typical ceiling. In the cover, the conditional exit probability is linear in \(1/T\), but its weighted cost is quadratic. Balancing these makes the *reciprocal* cover budget additive in the same series that controls the digit-tail union bound.

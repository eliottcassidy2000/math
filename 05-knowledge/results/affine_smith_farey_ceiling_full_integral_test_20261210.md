# A full series test for the exceptional Smith ceiling gauge

December 10, 2026. Extends the [second-log equality result](affine_smith_farey_ceiling_critical_second_log_zero_20261210.md). No finite list of extra logarithmic thresholds is needed: there is one convergence/divergence test. The covering device prices an entire continued-fraction tail in one Farey interval, then varies the stopping threshold with the remaining covering budget.

Let \(E\) be the exceptional ceiling over one unit density band, and let \(F:[1,\infty)\to[1,\infty)\) be nondecreasing, with \(F(2x)\le C F(x)\) (large \(x\) suffices). For sufficiently small \(r\), put
\[
 h_F(r)=\frac{F(\log\log(1/r))}{\log^2(1/r)}.
\]
If needed, first interpolate \(\log F(x)\) linearly as a function of \(\log x\) between successive dyadic \(x\). Doubling makes the interpolated factor comparable to \(F\), and its bounded logarithmic slope makes the resulting gauge eventually monotone. Then
\[
 \boxed{\quad \mathcal H^{h_F}(E)=0 \ \text{if }\sum_j F(j)^{-1}=\infty,\qquad
 \mathcal H^{h_F}(E)=\infty \ \text{if }\sum_j F(j)^{-1}<\infty.\quad}
\]
For example at \(F(j)=j\log j\,(\log\log j)^\alpha\) the cutoff is zero for \(\alpha\le1\) and infinite for \(\alpha>1\), and the same conclusion holds after any fixed number of additional iterated-log factors.

## A single tail interval has a squared threshold discount

The [Farey cost estimates](affine_smith_farey_ceiling_second_log_gauge_20261210.md) give cost \(O(|I|F(\log(b+d))\,bd/(b+d)^2)\) for the image of a Farey interval with denominator pair \(b,d\). In a depth-\((j-1)\) continued-fraction cylinder of length \(\ell\) with convergent denominators \(q,q'\), the entire tail \(a_j\ge B\) (\(B\ge2\)) is bounded by the convergent and the intermediate fraction of denominator \(Bq+q'\). This follows directly by parametrizing the remaining continued-fraction tail in \((0,1/B]\). The corresponding Farey interval has length at most \(2\ell/B\) and denominator ratio at least \(B\). Thus if \(\log q\le Kj\) and \(\log B=O(j)\), its image costs at most
\[
 C_F \ell F(j)/B^2.
\]
The conditional probability of this tail is at least \(c/B\) uniformly in the prefix. As before, remove cylinders at any depth \(j\ge J-1\) with \(\log q_j>Kj\) at cost \(O(e^{-c'J})\) for sufficiently large fixed \(K\). The proof is the conditional moment estimate for \(q_j^\theta\) and the full-cylinder cost \(O(\ell F(\log(2q_j)))\); doubling bounds \(F\) by a polynomial, which the moment tail absorbs. This exclusion can only reduce the remaining length.

## Divergence: a finite budget schedule

Fix a large budget parameter \(H\), and start at depth \(J\) with \(y_{J-1}=1\). Set \(\Delta_j=1/(H F(j))\). At step \(j\) let
\[
 B_j=\left\lfloor\gamma y_{j-1}/\Delta_j\right\rfloor,\qquad
 \gamma=c/8.
\]
If \(B_j\ge2\), cover in each surviving parent cylinder the tail \(a_j\ge B_j\) by its single tail interval, and set \(y_j=y_{j-1}-\Delta_j\). The surviving total length is at most \(y_j^2\) by induction: \(1-c/B_j\le(1-\Delta_j/y_{j-1})^2\) for this choice of \(\gamma\). Also \(B_j\ge\gamma y_{j-1}/(2\Delta_j)\). Hence the cost at step \(j\) is at most \(C_F F(j)\Delta_j^2=C_F\Delta_j/H\). The bound \(\log B_j=O(j)\) used in the tail cost holds for fixed \(H\) and sufficiently large \(J\), since \(B_j\le H F(j)\) up to a constant and \(F\) grows at most polynomially.

If \(B_j<2\), stop the schedule and cover every surviving parent cylinder in full. Such a stopping step must occur in finite time, because the divergent sum of \(\Delta_j\)'s otherwise eventually exceeds 1, whereas \(B_j\ge2\) always forces \(0<\Delta_j<y_{j-1}\). At this step \(y_{j-1}=O(\Delta_j)\), so the final cover costs at most \(C_F F(j)y_{j-1}^2=O_F(H^{-2})\). The intermediate steps cost \(O_F(H^{-1})\), since \(\sum \Delta_j\le1\) before termination. All covers have diameters tending to zero with \(J\), including the removed branch covers, and the terminal step covers paths with no hit. Let \(J\to\infty\) and then \(H\to\infty\). This proves zero measure for the entire set without a Lebesgue-null exception.

## Convergence: the pushed measure beats the target cost

If \(\sum 1/F(j)<\infty\), choose \(L(j)\uparrow\infty\) so slowly that \(\sum L(j)/F(j)<\infty\). For instance bound the reciprocal tail after the start of block \(m\) by \(2^{-m}/m\) and take \(L=m\) on that block. By the uniform upper digit tail and union bound there is a positive Lebesgue measure set \(U\) on which
\[
 a_j\le A F(j)/L(j)\qquad\text{for all }j
\]
with one fixed large \(A\). At Farey order \(N\), consecutive convergents and intermediate fractions give a denominator ratio bounded by a constant times the larger of the two nearby digits plus 1, at indices \(j\le C_0\log N\), as in the previous proof. Uniformly over those indices, \(F(j)/L(j)=o(F(\log N))\): split at any fixed \(j_0\), use doubling to bound \(F(j)/F(\log N)\) on \(j\le C_0\log N\), and then send \(j_0\to\infty\); convergence of the series implies \(F(\log N)\to\infty\). Since the denominators sum to more than \(N\), every order-\(N\) cell meeting \(U\) has length \(o(F(\log N)/N^2)\). The preimage of a ceiling interval of diameter \(r\) meets at most one order-\(\lfloor\frac12\log_p(1/r)\rfloor\) cell on irrational slopes. Thus the pushforward of Lebesgue measure on \(U\) has mass \(o(h_F(r))\) in every interval of diameter \(r\), uniformly. Its positive mass forces infinite \(h_F\)-Hausdorff measure.

The decisive square in the divergent proof comes from two separate charges: the large digit event occupies \(O(1/B)\) of its parent, and its higher Farey denominator ratio saves a further factor \(1/B\) in the image cost. Treating those as distinct makes the variable-threshold schedule work at every divergent boundary.

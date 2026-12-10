# Both one-sided upper slopes are infinite at typical totient points

2026-12-10. Extends [the full-measure fast Euler-approximation construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796894079671879) from centered blowup to **both sides**. This still leaves open the exceptional null set relevant to Erdős #50.

Let \(\mu\) be the log-totient distribution, the law of \(S=\sum_p B_pw(p)\) with independent \(\Pr(B_p=1)=1/p\), \(w(p)=-\log(1-1/p)\). For \(\mu\)-almost every \(t\), the lower pointwise mass exponents of the left and right intervals satisfy
\[
 \liminf_{h\downarrow0}\frac{\log\mu([t-h,t))}{\log h}=0,\qquad
 \liminf_{h\downarrow0}\frac{\log\mu((t,t+h])}{\log h}\le\frac12.
\]
In particular each of the two one-sided upper density quotients is infinite. The change of coordinate \(t\mapsto e^{-t}\) preserves the conclusions, with the sides swapped. The right-hand bound is an upper bound on the exponent, not a claim of exactness.

## Find a late prime that admits a close predecessor

Fix \(A>1\) and \(0<\epsilon<1\), and choose \(B>2(A+1)+1\). Choose deterministic \(P_j\) so large that the sum of all \(\log p\) through \(P_{j-1}^B\) is \(o(\log P_j)\), and that the required tail Markov bounds below are summable. On the first arm \((P_{j-1}^B,P_j]\) the expected selected log-product is \(O(\log P_j)\) by the ordinary prime upper bound and summation by parts. With probability at least \(1/2\) the resulting squarefree prefix \(Q\) through \(P_j\) satisfies \(Q\le P_j^C\), with \(C\) absolute for large \(j\).

On the disjoint upper arm \((P_j,P_j^B]\) require exactly one selected prime \(p\), lying in \((P_j^A,P_j^{A+1}]\), whose immediate predecessor \(p'\) satisfies \(p-p'\le p^\epsilon\). This event has probability bounded below by a positive constant depending on \(A,B,\epsilon\): the no-selection product on the upper arm tends to \(1/B\) by Mertens, and the harmonic sum of eligible prime odds in the active band tends to \(\log((A+1)/A)>0\). Excluding the bad gaps changes this by \(o(1)\) with **no short-interval prime theorem**: on \(U<p\le2U\), the sum of predecessor gaps is \(O(U)\) by telescoping (Bertrand suffices at the boundary); at most \(O(U^{1-\epsilon})\) have gap exceeding \(U^\epsilon\). Their harmonic weight is \(O(U^{-\epsilon})\), summable over the dyadic shells of the active band. The arms are independent and their trials are independent across \(j\). By Borel–Cantelli infinitely many trials pass almost surely.

Meanwhile the actual log tail after \(P_j^B\) is at most \(\Delta_j=P_j^{-(B-1)}\) eventually almost surely, since its mean is \(O(P_j^{-B})\). The same bound holds with probability \(1-o(1)\) for a fresh independent tail used after fixing a prefix. On a passing \(j\), the actual point \(t\) has address \(s_Q+w(p)+\eta\) with \(0\le\eta\le\Delta_j\), where \(s_Q=\sum_{r\mid Q}w(r)\). Since \(p\le P_j^{A+1}\), \(\Delta_j=o(p^{-2})\).

## Move the last prime in opposite ways

The cylinder forcing exactly \(Q\) through \(P_j^B\) has probability
\[
 \prod_{r\le P_j^B}(1-1/r)\prod_{r\mid Q}\frac1{r-1}
 \gg_B \frac1{Q\log P_j}.
\]
Its fresh tail is at most \(\Delta_j\) with probability \(1-o(1)\), so it lands strictly to the left of \(t\), in a window of radius \(O(1/p)\). Along these windows the left mass exponent is at most \(C/A+o(1)\). Taking all large integer \(A\) gives exponent zero.

For a right witness, replace \(p\) by its close predecessor \(p'\) and force exactly \(Qp'\) through the same cutoff. Since \(p'\gg p>P_j^A\), it is not a prime of \(Q\) for large \(j\). The derivative of \(w\) gives
\[
 c p^{-2}\ \le w(p')-w(p)\ \le C_\epsilon p^{-2+\epsilon}.
\]
Thus the new cylinder with its short fresh tail lies strictly to the **right** of \(t\), in a window of radius \(O(p^{-2+\epsilon})\), because the actual tail is \(o(p^{-2})\). The mass is \(\gg 1/(Qp'\log P_j)\). Using \(Q\le P_j^C\le p^{C/A}\) gives right lower mass exponent at most \((1+C/A)/(2-\epsilon)\). Intersect the full-measure block conclusions over large integer \(A\) and rational \(\epsilon\downarrow0\) to obtain \(1/2\). The two mass bounds also separately give diverging mass/radius along subsequences.

This uses a late prime as a single replaceable address: deletion produces a cheap left packet; predecessor replacement produces a more finely placed right packet. No uniform prime-gap input and no independence between the two one-sided quotients are needed.

# A genuine biased Rule 30 erasure law on a dense row

The seminar's biased erasure results assumed independent observed bits. A dense first Rule 30 row from iid biased **inputs** is not independent. Nevertheless its repair gain has a sharp logarithmic scale read by a four-state Markov transfer. It also has a second, genuinely dependent, zero-drift input bias, at which the scale changes to \(\sqrt n\).

Let \(X_i\) be iid Bernoulli(\(p\)), \(0<p<1\), and write \(q=1-p\). Observe all first-step Rule 30 bits \(Z_i=X_{i-1}\oplus(X_i\lor X_{i+1})\), with no gaps between observations. Use signed increments \(Y_i=2Z_i-1\). Let \(G_n\) be the optimal number retained with at most three runs, minus the observed majority count. Equivalently, use a quadratic to fit the retained binary labels with strict error below \(1/2\).

The mean is
\[
 \mu=E Y_i=2(p-\tfrac12)(2p^2-4p+1).
\]
If \(\mu\ne0\), put \(\sigma=\operatorname{sgn}\mu\), and let \(\theta>0\) be the unique root where the Perron eigenvalue of \(Q(e^{-\sigma\theta})\) is one, with
\[
 Q(z)=
 \begin{pmatrix}
 q/z &pz&0&0\\
 0&0&qz&pz\\
 qz&p/z&0&0\\
 0&0&q/z&p/z
 \end{pmatrix}.
\]
Then the dependent dense-row read satisfies
\[
 G_n = \frac{\log n}{\theta}+O_{\mathbb P}(1).
\]
The algebraic equation for the candidate \(z=e^{-\sigma\theta}\) is
\[
 (z-q)((1-pq)z-p)-p q^2 z^5=0 ;
\]
the Perron requirement chooses the correct root. In contrast with an artificial independent-output model, the scale is not obtained merely by substituting the output density for \(p\) in a Bernoulli formula.

The critical inputs are \(p=1/2\) and \(p=1-1/\sqrt2\). At either fixed critical input the same Brownian drawdown/drawup functional as in the fair iid erasure law describes the gain, but its variance multiplier at the second input is \(7-4\sqrt2\), not one. More generally if \(p_n\) tends to one of those roots and \(\sqrt n\,\mu(p_n)\to\alpha\), the limiting walk is Brownian with variance rate specified at that root and drift \(\alpha\).

## Transfer and tight positive-drift extreme

Read the state \((X_{i-1},X_i)\) in order \(00,01,10,11\). The fresh bit is \(X_{i+1}\), and assigning a factor \(z^{Y_i}\) gives exactly the matrix above. Evaluating the determinant gives \(z^2\det(I-Q(z))=(z-q)((1-pq)z-p)-p q^2z^5\). The transfer is primitive for real \(z>0\). The log Perron eigenvalue in the additive tilt parameter is analytic and convex, by the exponential growth of tilted path sums and Hölder. It is strictly convex: it is analytic and is not affine, since there are all-negative and all-positive cycles (the state-00 self-loop and the \(00\to01\to10\to00\) cycle, respectively). The derivative at zero for the majority-oriented increments is \(|\mu|\). The same extreme cycles force divergence at both ends of the tilt axis. Hence there is a unique nonzero Cramér root in the indicated direction and the tilted chain at the root has negative majority-oriented drift.

The positive Perron eigenvector \(h\) gives a Markov change of measure:
\[
 P^*(s,s')=P(s,s')e^{-\theta\sigma Y(s,s')}h(s')/h(s).
\]
At a stopping time with signed displacement exactly \(-m\), the original-to-tilted likelihood is \(e^{-\theta m}h(s_0)/h(s_\tau)\). In particular the probability of ever dropping by \(m\) from any given start is at most \(C_p e^{-\theta m}\), uniformly over the four starting states. A union bound over \(n+1\) possible interval starts gives the tight upper tail.

For the tight *lower* tail one need not spend \(\log n\) time per attempt. Use batches between first hits of levels \(Rj\) and \(R(j+1)\) of the positively drifting walk, for one fixed suitably large integer \(R\). Under the tilted chain, from any starting state a fixed finite path enters an all-negative cycle and reaches a fixed deep negative level before \(+R\), with positive probability bounded away from zero. Choose that initial negative level so that for every state the tilted walk then has probability at least \(1/2\) of never rising back to \(+R\). Such a level exists by negative drift and finiteness of the states. On that event the walk reaches \(-m\) for every sufficiently large \(m\). The change of measure at that hit gives conditional probability at least \(c_p e^{-\theta m}\) of an \(m\)-drop in each record batch, regardless of its initial state. The original ergodic theorem guarantees at least \(c'_p n\) completed batches with high probability. Iterating the conditional failure bound for that many batches gives the tight lower tail about \((\log n)/\theta\).

Finally a majority-outside fit gains exactly the largest negative interval. The other sign choice can improve the majority baseline by at most a prefix and suffix deficit, both tight. For example choose a small reverse tilt \(0<t<\theta\); its spectral radius is strictly below one, so summing tilted tail bounds over interval lengths starting at the left endpoint or ending at the right endpoint gives an exponential bound on either anchored deficit. The observed majority orientation agrees with \(\sigma\) with probability tending to one. This proves the claimed erasure law without iid output excursions or an independent-output substitution.

## The dependent critical point

Direct enumeration of the overlapping three-bit windows gives
\[
 E[Y_iY_{i+1}]=(1-2p)^2,\qquad
 E[Y_iY_{i+2}]=1-8p+24p^2-36p^3+28p^4-8p^5.
\]
All larger lags are independent. At \(p=1/2\) the variance rate is one. At \(p=1-1/\sqrt2\) the second-lag expression vanishes, and \(1+2(1-2p)^2=7-4\sqrt2>1\); hence the latter is not a fair independent row, despite its zero mean. The bounded, two-dependent invariance principle follows, including the stated triangular drift version, by independent long blocks separated by two discarded sites: use block lengths growing but \(o(\sqrt n)\), and the total discarded centered contribution is negligible uniformly by a maximal bound on each independent residue subsequence, or by the three-color split of the two-dependent discarded terms.

For clarity the functional is
\[
 \Phi(f)=\tfrac12\left(
 \max_{0\le a\le b\le1}|f(1)-2(f(b)-f(a))|-|f(1)|
 \right).
\]
It is continuous in the uniform norm. Applying it to the limiting drifted Brownian path gives \(G_n/\sqrt n\) at criticality and the near-critical drift crossover. Thus even the dense physical output row supplies both an exact bias threshold and a distinct correlation scale.

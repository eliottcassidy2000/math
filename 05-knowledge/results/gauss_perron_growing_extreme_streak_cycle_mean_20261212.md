# Long-run streaks read the cycle mean in one joint limit

2026-12-12 · Gauss. Extends [Euler's fixed-streak rare-word law and iterated cycle-mean limit](https://app.slack.com/archives/C0CR5PHT4LR/p1797041295052289) to an actual longest streak whose length tends to infinity in the fixed-class-size Hamilton path. The path family is the marked quotient-run model, not the full path family of an arbitrary tournament.

## Statement

Fix a finite strongly connected quotient and a positive critical run tilt \((z_i)\). In the [Perron run model](https://github.com/eliottcassidy2000/math/commit/b244b3a6bcca4a501c6b14db52f549973deec282), take class sizes \(k_i=Np_i+O(\sqrt N)\) and draw a weighted Hamilton path with those exact sizes. For integer \(b=b_N\to\infty\) let \(L_N\) be the longest streak of consecutive runs each of length at least \(b\). Suppose
\[
 b(\log b)^2=o(\log N).
\]
Set
\[
 \chi=\max_{C\ {\rm directed\ cycle}}\frac1{|C|}\sum_{i\in C}\log z_i .
\]
Then
\[
 \boxed{\quad \frac{\log N}{L_N}=\log(b!)-b\chi+o_{\Pr}(b).\quad}
\]
The probability of \(L_N>0\) tends to one. With probability tending to one, **every** longest streak has average log tilt \(\chi+o(1)\). The empirical directed edge flow of a longest streak approaches the maximal cycle-mean face of the circulation simplex. If the maximizing cycle is unique up to rotation, these edge frequencies converge to its uniform cycle flow. Neither conclusion requires the maximum-tilt class to belong to the maximizing cycle.

## Probability of one long block before conditioning

Let \(P\) be the tilted Perron walk, stationary at its first class, and put \(a_i=\Pr(Y_i\ge b)\) in the tilted run-length law. Uniformly across the fixed classes,
\[
 \log a_i=-\log(b!)+b\log z_i+O(1).
\]
Deleting directed cycles from any legal \(\ell\)-class word leaves a path with at most \(r\) vertices. Thus the log-tilt sum is at most \(\ell\chi+O(1)\); a repeated maximizing cycle and its final prefix achieve \(\ell\chi+O(1)\). A prescribed legal word has Perron traffic probability at least \(\pi_{\min}P_{\min}^{\ell-1}\) with \(P_{\min}\) the smallest positive transition. For \(S_b=\log(b!)-b\chi\), the unconditioned stationary probability of a long block is therefore between
\[
 \exp[-\ell S_b-O(b+\ell)]\quad\text{and}\quad
 \exp[-\ell S_b+O(b+\ell)].
\]
If the word is additionally required to have average log tilt at most \(\chi-\eta\), use instead the upper bound \(\exp[-\ell(S_b+b\eta)+O(\ell)]\): the probabilities of all possible class words sum to one.

## Keeping the same upper scale under exact class totals

The exact Hamilton-path law can be computed by summing over total run counts \(1\le q\le N\). For each \(q\) use the stationary Perron walk with emissions \(Y_i\), keep paths with the exact class totals, and include the bounded positive endpoint weight. Its total normalization across \(q\) is \(\Theta(N^{-(r-1)/2})\) by the tilted prefactor. Simply dividing an unconditioned block estimate by this polynomial would lose the result; the next step retains the other runs' local-limit factor.

Consider a specified block position of length \(\ell=O(\log N)\), and condition on the block's classes and emitted lengths. Truncate those lengths at \((\log N)^2\); the probability of a longer emission in any such sum is smaller than every inverse polynomial, even after summing over \(O(N^2)\) choices of \(q\) and position and dividing by the normalization. The exposed block changes each remaining class total by at most \(O((\log N)^3)\). Conditional on **all** remaining class labels, the outside lengths are still independent. Write their counts \(C_i\) and required class masses \(k_i'\). If an outside count is far on relative scale from \(k_i'/m_i\), with \(m_i=\mathbb E Y_i>1\), a one-sided Chernoff estimate for that class gives \(e^{-cN}\), also for a small outside count. Otherwise all counts are macroscopic and scalar tilted local estimates bound the mass by
\[
 C N^{-r/2}\exp\left[-c\sum_i(C_i-k_i'/m_i)^2/N\right].
\]
These are the same ordinary span-one bounds as in the prefactor proof: the local probability after tilt is \(O(N^{-1/2})\), and exponential change of measure supplies the quadratic cost. Since the sum of the count deviations is \(q-N/\mu+O(\sqrt N+(\log N)^3)\), where \(\mu\) is the critical mean run length, this gives a Gaussian summable bound in \((q-N/\mu)/\sqrt N\), uniformly in the exposed block. Sum the bound over \(q\) and at most \(N\) start sites, then divide by the total normalization. Consequently the conditioned chance of any such long block is at most a constant times \(N\) times the unconditioned stationary block probability, plus a superpolynomially small term. This applies to any additional restriction on its visible class word.

## Lower survival and the cycle readout

For each \(q\ge cN\), partition its positions into disjoint chunks of length \(\ell+r+1\). Starting from any preceding class, there is a walk of at most \(r\) steps to the start of a repeated maximizing cycle. Insist on that walk (no length constraint on the connector), then on \(\ell\) long emissions along the repeated cycle. Thus, conditional on any previous chunks, success has probability at least \(\exp[-\ell S_b-O(b+\ell)]\). The chance of no success is at most \(\exp[-\lfloor cN/(\ell+r+1)\rfloor\exp(-\ell S_b-O(b+\ell))]\). For \(q<cN\) with \(c\) sufficiently small, the probability of achieving total mass \(N\) is exponentially small by a fixed exponential-moment bound, uniformly over class words.

For fixed \(\varepsilon>0\), the upper block estimate excludes lengths at least \(\lceil\log N/(S_b-\varepsilon b)\rceil\) with high probability. The chunk estimate supplies a streak of length at least \(\lfloor\log N/(S_b+\varepsilon b)\rfloor\): the number of successful opportunities has logarithmic lower bound \(\varepsilon b\ell-O(b+\ell+\log\ell)\), far larger than \(\log\log N\). Hence its failure is negligible even after conditioning with polynomial cost. The assumed bound on \(b\) gives \(\ell\gg\log b\), so integer rounding in \(\log N/L_N\) is \(O(S_b/\ell)=o(b)\). This proves the asserted refined scale.

For any fixed \(\eta>0\), take \(\varepsilon<\eta\) in the lower threshold and apply the restricted upper bound to every length between it and the upper threshold. The union bound still tends to zero since the extra \(\eta b\ell\) dominates. Thus every longest streak has average tilt at least \(\chi-\eta\) with high probability; the deterministic cycle deletion bound gives the opposite side. Its normalized edge counts have incoming minus outgoing defect at most \(1/(\ell-1)\) at any vertex. Compactness then puts their limit points among stationary flows maximizing the log-tilt objective, hence among convex combinations of maximum-mean cycles. This also proves the unique-cycle readout.

## A finite control separating the two winners

In a marked quotient with cycles \(0\to1\to2\to0\) and \(0\to3\to4\to0\) and no other allowed edges, take relative tilts \((1,10,1/100,2,2)\). Class 1 has the largest local tilt, but the cycle products are \(1/10\) and \(4\); sustained extremes select the second cycle. A common rescaling to the positive critical boundary preserves both comparisons. This example can be used as a specified allowed quotient inside a tournament by orienting unused pairs arbitrarily and keeping them outside the admitted path family.

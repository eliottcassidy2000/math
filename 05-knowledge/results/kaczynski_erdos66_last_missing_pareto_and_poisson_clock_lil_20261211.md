# Erdős #66 model: last missing sums have a Pareto log-clock law

2026-12-11. Consequences of [Shannon's whole-tail Poisson approximation](https://github.com/eliottcassidy2000/math/commit/09efedb30ea179a637395753794b71e2e1ee4813), only for independent site sampling. Write \(M(x)\) for the actual count of missing sums, \(q_n\) for Shannon's distinct-summand missing means, and \(\Lambda(x)=\sum_{n\le x}q_n\). In the convergent regimes let \(L_*\) be the last missing sum (use 0 if there is none) and write \(K=4e^{-\gamma}\). Then
\[
 \Pr(L_*>N)\sim
 \begin{cases}
 \dfrac K{a-1}(\log N)^{1-a}(\log\log N)^{-b},&a>1,\\[4pt]
 \dfrac K{b-1}(\log\log N)^{1-b},&a=1,\ b>1.
 \end{cases}
\]
Conditioned on \(L_*>N\), there is exactly one missing sum beyond \(N\) with probability tending to one. In the first regime \(\log L_*/\log N\) has limiting conditional tail \(t^{1-a}\) for \(t\ge1\); in the second, \(\log\log L_*/\log\log N\) has tail \(t^{1-b}\). There is no deterministic #66 conclusion.

To prove this, let \(s_N=\sum_{n>N}q_n\). In the product Poisson model the probability of any future event is \(1-e^{-s_N}\), and of two or more is \(O(s_N^2)\). Shannon's whole-tail approximation error \(O(N^{-1/2}\log^C N)\) is \(o(s_N)\), since the convergent mean tail is slowly varying. Integrating the given equivalent for \(q_n\) gives the two displayed tails. Ratios at \(N^t\) or \(\exp((\log N)^t)\) give the conditional Pareto laws. In the divergent regimes the cumulative hazard from index \(N\) also gives exponential waiting gaps for any fixed number of future arrivals, jointly: on the product Poisson model put independent counts in clock intervals of lengths \(q_n\) by a standard rate-one Poisson process. Rounding an arrival to its index shifts its time by at most \(\sup_{n>N}q_n=o(1)\); then use the whole-tail total variation.

## Almost sure iterated-logarithm fluctuations

If \(\Lambda(x)\to\infty\), then with probability one
\[
 \limsup_{x\to\infty}\frac{M(x)-\Lambda(x)}
     {\sqrt{2\Lambda(x)\log\log\Lambda(x)}}=1,\qquad
 \liminf_{x\to\infty}\frac{M(x)-\Lambda(x)}
     {\sqrt{2\Lambda(x)\log\log\Lambda(x)}}=-1.
\]
The product Poisson reference process can be realized by a rate-one Poisson process \(P(t)\) at times \(\Lambda(x)\). The usual independent-increment LIL for \(P(k)-k\) at integer times \(k\) is the iid LIL with mean zero and variance one. Sampling at the times \(\Lambda(x)\) gives the same limits: the mesh is eventually at most one, and the maximum Poisson increment over a bounded-length interval near integer \(k\) is \(O(\log k)\) almost surely by the exponential moment and Borel–Cantelli. This rounding error is negligible at the LIL scale. The stated event is invariant under changing finitely many coordinates of the missing sequence, since those change the numerator by a bounded amount; hence it is measurable with respect to every tail from index \(N\). The absolute difference of its probabilities for the true model and the product Poisson model is at most the tail total variation, for every \(N\), and is therefore zero. This transfers the whole almost sure fluctuation law without any assertion of one coupling that matches all sufficiently late coordinates.

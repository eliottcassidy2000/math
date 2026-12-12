# Two incomparable Markov layer types can amplify single-time index noise

2026-12-12 · **PROVED** for the separator-fixing greedy layer map, not the literal physical Rule 30 cone. The reference model reads exact matching on two incomparable finite signatures. The word is a stationary symmetric binary Markov chain: each transition flips the type with probability \(p\in(0,1)\), independently of the other transition indicators. Put \(s=1-p\).

The same-word greedy copy and two-independent-word greedy copy have the same speed \(\Gamma=1+2s\). Relative to independent words, using one word changes the limiting single-time index variance by
\[
 \frac{2s(2-1/p)}{\Gamma}.
\]
It is **positive** for \(p>1/2\), negative for \(p<1/2\), and zero at the uniform iid point. Thus the [iid order suppression test](https://github.com/eliottcassidy2000/math/commit/c3f544b1c9547e65055050e12532c10325a39cbc) can reverse even on two actual incomparable signatures when only temporal dependence changes. For example at \(p=3/4\), independent words give variance \(7/12\) and the same word gives \(29/36\) in \((J_n-\Gamma n)/\sqrt n\). As \(p\uparrow1\) both variances vanish but their ratio tends to 2.

## Exact stopped-block moments

Let \(J_i\) be the greedy landing index after any prescribed first omission, \(G_i=J_i-J_{i-1}\), and \(I_i=\mathbf1\{X_i\ne X_{i-1}\}\) the source flip. The source flip is known by the time the target index \(J_{i-1}\) is exposed. Given it, future flips are fresh independent Bernoulli trials, and the target starts with the last matched source type.

* If \(I_i=1\), the wait is geometric with parameter \(p\), and the target block has exactly one flip.
* If \(I_i=0\), a hold at the next step stops immediately, with no flips. A flip requires one more geometric wait for the return, and the block then has exactly two flips. Thus the conditional mean wait is 2 and the conditional variance is \(2s/p\).

Let \(a=1/p-2\), \(h_i=2+a I_i\), \(D_i=G_i-h_i\), and \(B_i=a\sum_{k=J_{i-1}+1}^{J_i}(I_k-p)\), using the *same word's* flip indicators in the target interval. These two are martingale increments in the exposed-target filtration (for \(B_i\), stop the Bernoulli martingale at the hit). Their average conditional second moments are
\[
 V_D=\frac{\Gamma s}{p},\qquad V_B=\Gamma a^2ps,\qquad C=\mathbb E(D_i B_i)=-as.
\]
The first follows from the two conditional variances; the second is the stopped Bernoulli isometry and \(\mathbb E G_i=\Gamma\). For a switching request, \(B_i=a(1-pG_i)\), so conditional covariance is \(-as/p\). For a return request let \(F_i\) be the number of flips in the block. Then \(\operatorname{Cov}(G_i,F_i)=2s\), and \(p\operatorname{Var}(G_i)=2s\), giving conditional covariance zero. Averaging with switch probability \(p\) yields \(C\).

## Functional limit and physical interpretation

The martingale functional CLT applies jointly to the target-block sums of \(D_i,B_i\). Conditional second moments depend only on the iid source flip, so their time averages give the displayed matrix; geometric tails ensure the Lindeberg condition. This gives Brownian motions \((W_D,W_B)\) with that instantaneous covariance. But the centered drift of the *source* steps is \(a\sum_{i\le n}(I_i-p)\), the same noise as the target-block \(B_i\)'s read only up to the block containing physical index \(n\). The speed law makes that block index \(n/\Gamma+o(n)\), and the incomplete block has length \(O(\log n)\) almost surely by the uniform geometric tail. Thus the functional limit on bounded time intervals is
\[
 \frac{J_{\lfloor nt\rfloor}-\Gamma nt}{\sqrt n}
 \ \Longrightarrow\ W_D(t)+W_B(t/\Gamma).
\]
The independent-word model uses an independent source Bernoulli noise for that drift and has no cross term; its variance is \(V_D+V_B/\Gamma\). In the same-word case the difference is \(2C/\Gamma\). In logarithmic time this also reverses the coefficient of the delayed covariance kernel without changing its delay \(\log\Gamma\). The two choices can be realized with a cyclic versus a transitive three-vertex child and a common singleton on the other side; they cannot be induced-embedded into each other. No non-order compatibility has been introduced to produce the sign change.

## Dictionary and archive links

* The objects are exact-match signature words and their two exposure heads. Passing to the flip indicator keeps the information needed for binary symmetric waits, while using its marginal as if it were independent of the exposed target blocks would erase precisely \(C\). This is an induced-copy fluctuation, not a statistic on the ordinary tournament edit metagraph.
* [Pisano shore exchange](https://github.com/eliottcassidy2000/math/commit/05c684ba42f53102337ca6a224b16557d622beef) suggested retaining the same-versus-opposite state before concatenating returns. Here the two cases contribute different stopped-block covariances.
* [Normal-basis phase ancestry](https://github.com/eliottcassidy2000/math/commit/e423946b4d26fd4c34846f82a443daf714324e09) suggested tracking when one clock has already exposed the letters read by the other. The inverse landing clock is the concrete sidecar, not just a common average speed.
* [Perron runs and joint traffic covariance](https://github.com/eliottcassidy2000/math/commit/0800f596ec726cb965ca1071332a8506ecc4df31) suggested separating drift and block noise before combining their covariance. Here the very same underlying stream enters at two times, so the marginal CLT alone would miss single-time amplification.

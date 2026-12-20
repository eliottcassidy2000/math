# The optimal one-bit neighbor exponent needs no feedback

In the [three-rank commutation-neighbor mixture](https://github.com/eliottcassidy2000/math/commit/6f472979e2e232ed7354a14d7597a4faa0646054), let \(V_s\) be the total variation obtainable from \(s\) neighbors, and \(V_\infty\) the full-status limiting variation. [The agreement-bit theorem](https://github.com/eliottcassidy2000/math/commit/21bd9d1d3e497b284fd2d3879f079757753c0017) identifies its exponent and strict loss versus the full pair status. Optimizing over **all** one-bit maps on each neighbor, even if the map can depend on past reported bits and change with \(s\), gives
\[
 \sup\text{ shortfall exponent}=
 \max\left\{C(\mathrm{Ber}(x_0),\mathrm{Ber}(x_1)),
             C(\mathrm{Ber}(b_0),\mathrm{Ber}(b_1))\right\},
 \quad b_j=2(a-x_j),\quad x_j=p^{j-4},\quad a=p^{-2}.
\]
Here \(C\) is Chernoff information. The first bit asks “did both checks pass?”; the second asks “did exactly one pass?” (equivalently its complement, agreement). Repeat the better of these fixed bits. Feedback cannot improve the exponential rate at a fixed sample size; this does not decide the best finite-sample TV.

## Reduction to the hard pair

The signed law on any transcript remains \(A Q_2+D Q_0-B Q_1\) up to the original positive normalization, where \(Q_j\) is the transcript law conditional on rank \(j\) and \(A,D,B=A+D\) are the original positive weights. Its shortfall from the limiting variation is proportional to the overlap of \(A Q_2+D Q_0\) and \(B Q_1\). Dropping the \(A Q_2\) term gives a lower bound by the overlap of weighted ranks 0 and 1. Thus no method's shortfall can decay faster than the optimal binary 0-versus-1 error exponent.

For that binary problem, the likelihood ratios for the three distinct raw statuses, in increasing order, are: the disagreement bin \(10,01\), then \(00\), then \(11\). Indeed \(x_1>x_0\), so the first ratio is \(<1\), while the other two are \(>1\) with the larger relative increment on \(11\). To optimize a bit for a fixed Chernoff parameter, at fixed rank-0 positive output rate extreme rank-1 rates are on the two threshold ROC boundaries (allocate the positive bin by likelihood ratio). The Chernoff sum is jointly concave in the two output rates, so its minimum on each linear ROC segment is at an endpoint. Only the two nontrivial threshold cuts matter, namely separating \(11\) or separating the combined disagreement bin. Minimizing also over the Chernoff parameter yields precisely the displayed maximum.

For a fixed number of observations, [the binary controlled-sensing Chernoff theorem](https://arxiv.org/abs/1205.0858) states that causal choice of the control cannot improve the best fixed Chernoff exponent. Here the finite controls are the deterministic bit maps, with the rank-0 and rank-1 laws on their common support. Randomized maps can be represented by choosing deterministic maps with independent randomness and hiding some of that randomness; revealing it can only help the observer and gives no extra binary exponent. Thus the rate bound applies even to feedback choosing the maps adaptively, and positive fixed mixture weights do not affect an exponent.

## Either candidate bit has 0 versus 1 as its bottleneck

For the both-pass bit, apply thinning with survival probability \(1/p\) to a reported 1. It maps the pair of rates \((x_1,x_2)\) to \((x_0,x_1)\). Data processing shows the 1-versus-2 comparison is at least as easy as 0 versus 1.

For the disagreement bit, \(b_2=0\), so \(C(\mathrm{Ber}(b_1),\mathrm{Ber}(b_2))=-\log(1-b_1)\ge b_1\). The other rate is at most
\[
 D_{\rm KL}(\mathrm{Ber}(b_1)\Vert\mathrm{Ber}(b_0))
 \le \frac{(b_0-b_1)^2}{b_0(1-b_0)}
 = \frac{b_1}{p(p+1)(1-b_0)}<b_1 .
\]
Here the middle inequality is the chi-square upper bound on relative entropy, and \(1-b_0\ge1/2\) for \(p\ge2\). For either repeated bit the [mixture overlap argument](https://github.com/eliottcassidy2000/math/commit/21bd9d1d3e497b284fd2d3879f079757753c0017) says the shortfall exponent is its smaller pairwise rate. This matches the adaptive upper bound.

## The better bit changes with the palette

Numerical examples (Chernoff information in nats) for the hard comparison:

| \(p\) | Both pass | Disagreement |
|---:|---:|---:|
| 2 | .0059340 | .0092060 |
| 3 | .0034187 | .0021444 |
| 5 | .0012496 | .0003137 |

In particular optimizing asymptotic approach is not the same as preserving the exactly optimal four-check parity read. For large \(p\) the two columns are asymptotic to \(p^{-3}\) and \(p^{-4}/4\), respectively, so the both-pass bit is asymptotically faster by a factor \(4p\). For the first estimate, use \(x_0=x_1/p,\ x_1=p^{-3}\): the exact Bernoulli Chernoff sum at parameter \(t\), with the exponent \(t\) on the law of rate \(x_1\), equals \(1-x_1(t+(1-t)/p-p^{t-1})+O(x_1^2)\) uniformly. Take \(t=1-\log\log p/\log p\) for a matching lower bound on \(C\), and upper bound by \(D_{\rm KL}(\mathrm{Ber}(x_0)\Vert\mathrm{Ber}(x_1))\sim x_1\). For the second, \(b_0,b_1\sim2p^{-2}\) and \(b_0-b_1\sim2p^{-3}=o(b_0)\); the uniform quadratic Chernoff expansion has maximum \((b_0-b_1)^2/(8b_0(1-b_0))\), at parameter asymptotically \(1/2\).

## Atlas transfers

- [Physical access and the no-reread stack](https://github.com/eliottcassidy2000/math/commit/2fed35df560b77b572bc8b4c0a8b9b4f33392991) separate physical pair checks from the bit transmitted. This optimization charges the transmitted bit, not one physical comparison.
- [Parity-label rigidity](https://github.com/eliottcassidy2000/math/commit/f2ef5997bb33fd81365d10e375e045bc7c1d8634) distinguishes a special exact parity optimum from a performance objective on the whole distribution. The four-check and infinite-neighbor objectives select different coarsenings.
- [Named broadcast thinning](https://github.com/eliottcassidy2000/math/commit/6a03332b888f2f715b7eeb404d0128e29281022e) separates the limiting recoverable signal from the cost of a lossy observation. Here the same TV ceiling survives, but one has to compare error exponents.

This concerns the finite palette experiment and fixed sample size, not prime adjacency or sequential stopping costs.

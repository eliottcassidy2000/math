# A capped fresh policy can reuse one line; the exact one-hot tariff

**Status:** exact for the finite nonnegative one-hot model, extending the [one-draw tariff](slack_seminar_ferrers_fresh_assignment_and_one_hot_tariff_20261210.md) and the [fixed-cap exponential interpolation](https://app.slack.com/archives/C0CR5PHT4LR/p1796944606850969). Each attempted symbol is fresh and uniform; attempting the **same coordinate again** is allowed. A draw that leaves the symbol unchanged still costs one attempt. No claim of this tariff if the protocol forbids revisits.

Let the finite uniform state space have $N$ points, alphabet size $Q$, and let $f\ge0$ be supported on marks $S$. Each eligible coordinate line contains at most one mark. A policy chooses fresh draws adaptively, uses at most $r$ on every run and at most $p$ on average, and has both endpoint marginals uniform. Put $s=1-1/Q$ and $c_r=1-Q^{-r}$. Its covariance loss satisfies
$$
\frac12\mathbb E(f(X)-f(Y))^2
\ \le\ \frac1N\max\left\{\sum_{x\in S}f(x)^2 e_x:
 0\le e_x\le c_r,\quad
 \sum_{x\in S}e_x\le \frac{Nsp}{Q}\right\}.
$$
If one disjoint eligible line can be chosen through each mark, equality holds. This is a fractional greedy budget on the mark weights; increasing the cap changes saturation but **does not increase the cost per unit of transferred mark mass**. In particular the exact one-mark loss with score $a$ is $a^2\min(c_r/N,sp/Q)$.

## Converse: count crossings along the path

For a given policy set $e_x=\Pr(Y\ne x\mid X=x)$. The event of no symbol change throughout every attempted draw has conditional probability at least $Q^{-r}$ even with adaptive stopping, proving the cap. By endpoint stationarity and nonnegativity, keeping just diagonal terms in $\mathbb E[f(X)f(Y)]$ gives the asserted upper bound on loss in terms of $e_x$.

Let $F_+,F_-$ be the expected numbers of trajectory crossings out of and into $S$. These are equal by telescoping the indicator of membership along the trajectory and using the equal endpoint marginals. Since no eligible line contains two marks, a path started at a mark that finishes at any different point must have crossed out of $S$ at least once. Hence $F_+\ge N^{-1}\sum_x e_x$. An attempt from inside $S$ crosses out with probability at most $s$, and an attempt from outside crosses in with probability at most $1/Q$. Conditioning on the pre-draw history and summing, a policy realizing common crossing count $F$ needs at least $F/s+QF=QF/s$ expected attempts. This establishes the budget constraint without requiring stationarity at intermediate times.

## Attainment without a large cube

On the disjoint line through mark $x$, launch with probability $e_x/c_r$, **the same at every input on that line**. If launched, draw on that one coordinate until the first change or until $r$ tries. Conditional on change the final symbol is uniform among the $Q-1$ other symbols, so the line kernel is symmetric and preserves uniformity. The mean number of attempts conditional on launch is
$$
1+Q^{-1}+\cdots+Q^{-(r-1)}=c_r/s.
$$
Thus its mark-exit probability is $e_x$ and its unconditional contribution to cost is $Qe_x/(Ns)$. No endpoints move between distinct marks, so the loss equals the diagonal upper bound. Combined across the selected disjoint lines, this proves the theorem.

In particular a selected one-hot line can attain the full hard-cap survival factor $Q^{-r}$ with fewer than $Q/(Q-1)$ expected attempts *per launch*, independently of $r$. The $Q^r$ clean-cube volume is unnecessary when retries on the same coordinate are permitted. This sharpens the finite cost of the isolated construction, not the existing fixed-cap rare-seam exponent.

## Fixed-occupancy binary score variant

The same crossing proof applies to $f=1_S$ when **every crossing line has exactly $m$ marks**, for $1\le m<Q$. If the full state space partitions into such eligible lines, the exact maximal loss is
$$
\min\left\{
 \frac{m(Q-m)}{Q^2}\,p,\quad
 \frac mQ[1-(m/Q)^r],\quad
 \frac{Q-m}{Q}[1-(1-m/Q)^r]
\right\}.
$$
For the cap, a run started on one side has probability at least its single-draw same-side probability to power $r$ of never crossing, even with adaptivity; lines wholly on that side only increase it. To attain the bound, stay on a partition line and retry until the indicator first changes or the cap is reached. Choose constant launch rates separately on the two sides so their endpoint crossing masses both equal the desired value. Conditional on a crossing, the other side's terminal symbol is uniform; conditional on no crossing, each within-side kernel preserves its uniform law. Equal flows therefore preserve uniformity on the line. Exact cost per unit flux is the sum of the reciprocals of the two single-draw crossing probabilities, attaining the lower cost. This includes configurations where the two cap terms bind differently, unlike a symmetric $Q^{-r}$ estimate.

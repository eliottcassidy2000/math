# High Dickman cutoffs produce a Poisson escape clock

2026-12-10. Complements the [forward boundary-defect generating function](https://app.slack.com/archives/C0CR5PHT4LR/p1796894794540159), the [backward geometric law](https://github.com/eliottcassidy2000/math/commit/853291b17c244a3a466b1c0ef905ccedc3b1797c), and the [leading-pole escape rate](dickman_packing_first_pole_matches_stationary_escape_20261210.md). This proof works for every fixed odds tilt \(\theta>0\), without needing the roots of the finite-cutoff polynomial.

Let the stationary Dickman chain obey \(W_{i+1}=1+U_i W_i\), with iid \(U_i\sim\mathrm{Beta}(\theta,1)\), and write \(p_a=\Pr(W_0>a)\). As \(a\to\infty\), the stationary exceedance process
\[
 \sum_{i\ge1}\mathbf1_{\{W_i>a\}}\delta_{i p_a}
\]
converges to the rate-one Poisson process. In particular the forward exit time starting at the record reset \(W_0=1\), multiplied by \(p_a\), converges to \(\mathrm{Exp}(1)\). The backward exit from the inverse-height-tilted record mark has the same limit. These two limiting clocks are independent in the record-window law, so the total window, multiplied by \(p_a\), converges to \(\mathrm{Gamma}(2,1)\). A fixed convention for counting the reset site has no effect on the limit.

## Quantitative ingredients

Write \(W=1+X_\theta\), the generalized Dickman sum. The size-bias formula \(x f_{X_\theta}(x)=\theta\Pr(X_\theta\in[x-1,x])\), obtained by marking one Poisson jump, implies
\[
 \Pr(X_\theta>x+1)
 \le \frac{\theta}{x+1}\int_{x+1}^{\infty}\Pr(X_\theta\in[u-1,u])\,du
 \le \frac{\theta}{x+1}\Pr(X_\theta>x).
\]
The last bound uses that each point belongs to at most a length-one set of intervals in the integral. In particular \(p_{a+1}/p_a=O_\theta(1/a)\). The stationary sum has exponential moments; conversely \(p_a\ge\exp(-O_\theta(a\log a))\): require \(\lceil2a\rceil\) successive multipliers at least \(1-1/(4a)\). Starting anywhere \(\ge1\), that forces a height exceeding \(a\), and each prescribed multiplier has probability \(\gg_\theta1/a\).

The chain mixes in total variation geometrically. From two states \(x,y\ge1\), use the same multipliers for \(k-1\) steps, contracting the expected distance by \(\lambda^{k-1}\), \(\lambda=\theta/(1+\theta)\). One more transition from \(x',y'\) has TV distance \(1-(\min(x',y')/\max(x',y'))^\theta\ll_\theta|x'-y'|\), directly from the two scaled beta densities. Thus the distance from stationarity after \(k\) steps from \(x\) is \(O_\theta((x+\mathbb EW)\lambda^{k-1})\). In particular the stationary chain is geometrically absolutely regular by integrating the bound over its stationary starting height.

## No rare-event clusters

Given that \(W_0>a\), we have \(W_0\le a+1\) except on conditional probability \(O_\theta(1/a)\). For \(k\le a/2\) and \(W_0\le a+1\), the inequality
\(W_k\le k+(a+1)\prod_{j<k}U_j\)
shows that a new exceedance requires \(\sum_{j<k}(-\log U_j)\le 2(k+1)/a\). The summands are independent exponentials of rate \(\theta\), so by their density bound and simplex volume the probability is at most \((C_\theta/a)^k\). Summing through \(a/2\) is \(O_\theta(1/a)\). From \(a/2\) onward, the TV bound makes the probability of any subsequent hit by time \(L\) at most \(L p_a+O_\theta(a\lambda^{a/2-1})\), still conditioned on the bounded initial height. Thus for \(L=\lfloor p_a^{-1/2}\rfloor\), the conditional probability of any further hit in the next \(L\) steps is \(o(1)\).

A stationary block of length \(L\) has expected \(Lp_a\) hits, and probability of at least one hit \((1+o(1))Lp_a\): the difference between expectation and hit probability is the sum over hit sites of the probability that another hit follows in the same block, bounded by the preceding estimate times \(Lp_a\). The same estimate disposes of multiple hits. Split a time window of \(O(1/p_a)\) into such blocks separated by gaps of \(\lceil a^2\rceil\). The discarded gaps have total expected hits \(O(a^2p_a^{1/2})=o(1)\). By absolute regularity, the joint block generating function differs from the independent product by at most the number of blocks times \(O_\theta(\lambda^{a^2-1})\), negligible by the lower bound for \(p_a\). Each independent block is a rare Bernoulli event with probability \((1+o(1))Lp_a\), giving the rate-one Poisson limit (simultaneously on finitely many scaled subintervals).

## Initial conditions at a record

From reset 1, use monotone coupling with a stationary start, so the chance of a hit in the first \(a^2\) steps is at most \(a^2p_a\). At that time the forward TV error is exponentially small and the skipped time is negligible after scaling. For the backward law the initial record mark has density \(w^{-\theta}/\mathbb E W^{-\theta}\) with respect to stationarity, bounded uniformly in \(w\). The first backward \(a^2\) steps have hit probability \(O_\theta(a^2p_a)\). An event farther in the past is asymptotically independent of this bounded initial weight by the forward stationary TV mixing estimate, applied from time \(-a^2\) to time zero. Thus the same stationary Poisson limit controls its first backward hit. Finally the backward mark and the forward reset waits are independent by the [record trajectory theorem](erdos50_totient_record_reset_future_trajectory_20261210.md). This supplies the claimed independent exponentials and their gamma sum.

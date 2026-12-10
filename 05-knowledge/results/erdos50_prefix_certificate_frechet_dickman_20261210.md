# Extreme values of the marked-totient prefix certificates

2026-12-10. A distributional refinement of [Euler's log–log integral test](https://app.slack.com/archives/C0CR5PHT4LR/p1796909663193949) for the marked version of Erdős #50. It prices what a long empty window actually certifies, including the random cost of matching the past, rather than scoring the gap alone.

Let X=Σ_p B_p a_p[-log(1−1/p)], where B_p are independent Bernoulli(1/p) and the vectors a_p have bounded norm. Write μ for its law. List the selected primes in increasing order; for two consecutive ones P_j,Q_j set h_j=(log Q_j)^2/Q_j. Let C_j be minus the log probability that an independent sample agrees with the given sample at every prime strictly below Q_j. Define the *prefix certificate score* R_j=log(1/h_j)/(C_j+log 2). Scores at finitely many initial radii ≥1 can be discarded.

**Theorem.** The point process of (j/N,R_j/N), for 1≤j≤N, converges away from score zero to a Poisson random measure on [0,1]×(0,∞) with intensity
\[
                  ds\,e^{-\gamma}\, dz/z^2.
\]
Consequently the limiting distribution of max R_j/N at z>0 is exp(−e^{−γ}/z). For the actual small-ball exponents D_X(h)=−log μ(B(X,h))/log(1/h), one has D_X(h_j)≤1/R_j eventually almost surely. In particular, for every y>0,
\[
 \liminf_{N\to\infty}\Pr\{N\min_{j\le N}D_X(h_j)\le y\}
                 \ \ge\ 1-\exp(-e^{-\gamma}y),
\]
where one may start the minimum at the first h_j<1. The certificate law is exact; this last statement is one-sided and does not classify exceptional derivative points or exclude cheaper matches.

## Occupancy coupling and the cost mark

Put a unit-rate Poisson process on consecutive prime cells of lengths b_p=−log(1−1/p). Nonempty cells give exactly the Bernoulli model. Almost surely only finitely many cells contain multiple points, by summability of b_p². Denote Poisson arrival times by T_j and their next gaps by E_j=T_{j+1}−T_j. Prime cells containing consecutive arrivals therefore coincide eventually with consecutive selected primes, with a finite random index shift. In the proof we index by arrivals; a finite shift deletes or adds a finite random number of indices at either end of the window. At the beginning each fixed score divided by N vanishes; at the end a fixed number of deterministic boundary indices have probability O(1/N) of an exceedance, so truncating the random shift at any fixed bound and then taking the bound to infinity justifies the switch.

Mertens' product theorem and the vanishing cell widths imply log P_j=e^{T_j−γ}(1+o(1)) almost surely; the same relation holds for Q_j and T_{j+1}. The exact cylinder cost is
\[
 C_j=\sum_{p<Q_j}b_p+\sum_{\substack{p<Q_j\\B_p=1}}\log(p-1).
\]
The first sum is O(T_{j+1}+1), negligible relative to log P_j since T_j∼j and E_j=O(log j) almost surely. Replacing log(p−1) by log p costs at most the same first sum. The finite multiplicities in the Poisson model contribute only a fixed path-dependent error. For late arrivals each log p is within a relative o(1) of e^{T_i−γ}, and a fixed number of early terms contributes o(log P_j). Thus
\[
 C_j+\log 2=(1+o(1))\log P_j\,U_j,\qquad
 U_j=1+\sum_{i<j}e^{-(T_j-T_i)}.
\]
All o(1)'s here are along the coupled path. Since log(1/h_j)∼log Q_j, the exact score is (1+o(1))e^{E_j}/U_j. In particular the past is stored by one state, propagated by U_{j+1}=1+e^{-E_j}U_j.

## Rare scores, with the mark retained

Adjoin iid gaps at negative indices so the process U can be taken stationary. Omitting the extra past changes U_j by a term exponentially decreasing almost surely, since T_j∼j. Let U_j^(m) sum only the previous m gaps (plus the leading 1). Its expected difference from stationary U_j is O(2^{−m}); each omitted term of depth k has expectation 2^{−k}. The current gap is independent of both past prices. Writing Z_j=e^{E_j}/(NU_j), the conditional law at any fixed z>0, for N large, is exactly
\[
 \Pr(Z_j>z\mid\text{past})=\frac{1}{NU_jz}.
\]
Replacing U by U^(m) changes the sum of expected threshold indicator differences by O(2^{−m}/z). This works jointly over any finite list of score thresholds. It also preserves tests of a Borel mark set with boundary null for U: for any δ>0, events with a mark disagreement cost at most (1/(Nz)) times the probability that the prices differ by >δ or U is within δ of the mark boundary. Summing, then letting m grow and δ decrease, makes this vanish.

Take m=ceil(log N). Partition the indices into blocks of length floor(sqrt N), dropping m boundary indices between blocks. The truncated processes in the retained blocks are independent since their gap registers are disjoint. The dropped indices have expected O(m/sqrt N) exceedances at threshold z. For any i<j, conditioning on the past of j (which knows the i-event) bounds a pair of exceedances by 1/(N²z²); the sum of within-block pair probabilities is O(N^(-1/2)). Thus the retained blocks give a law of small numbers for counts in any finite collection of disjoint time/score rectangles. Their means follow by summing the conditional formula. More precisely the limiting marked intensity is
\[
                    ds\,\frac{\Pr(U\in du)}{u}\,\frac{dz}{z^2}.
\]
This proves point-process convergence away from score zero (expected counts bounded there) and in particular that record-scale prices have the inverse-price tilted distribution. Returning from stationary scores to the original scores uses the pathwise relative o(1), ignoring finitely many early values and narrowing/widening rectangle score thresholds; the limit has no atoms on these thresholds.

## The constant and the certified ball

The stationary backward points relative to an arrival form a unit-rate Poisson process on (0,∞) under the two-sided gap construction. Hence U=1+V where V is a Poisson sum of points on (0,1) with intensity du/u. Its Laplace transform is
\[
 L(t)=\mathbf E[e^{-tV}]=\exp\!\left(\int_0^1(e^{-tu}-1)\frac{du}{u}\right).
\]
Direct differentiation gives (tL(t))'=e^{-t}L(t), so E[1/U]=∫_0^∞e^{-t}L(t)dt=lim_{t→∞}tL(t)=e^{−γ}; the last identity follows from ∫_0^t(1−e^{-v})dv/v=log t+γ+o(1). This is the Dickman prefix price, not a fitted constant from prime data.

Conditional on the history through Q_j (on the Bernoulli prime filtration), the realized tail beyond Q_j has expected norm O(1/Q_j); the selected term at Q_j is also O(1/Q_j). Consequently the center's tail from Q_j onward is at most h_j/2 eventually: the conditional failure probabilities are O(1/(log Q_j)^2), summable almost surely as log Q_j grows exponentially in j. For an independent matching sample, the expected norm from Q_j onward is O(1/Q_j) even after the exact match strictly below Q_j, so its tail is less than h_j/2 with probability at least 1/2 for all sufficiently large Q_j. The triangle inequality gives μ(B(X,h_j))≥e^{-C_j}/2. The eventual pathwise qualifier does not alter the probability lower bound from record-scale certificates, since finitely many early scores vanish after scaling by N.

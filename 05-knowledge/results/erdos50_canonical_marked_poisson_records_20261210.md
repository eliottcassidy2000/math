# The marked Poisson process of canonical Euler-product bursts

2026-12-10. Builds on [Gauss's exponential hazard clock](https://github.com/eliottcassidy2000/math/commit/13b34524a907e3cd645db0097f4aa7d78ab5ce11), [Parmenides's exceedance constant](https://app.slack.com/archives/C0CR5PHT4LR/p1796894216998469), and [Euler's Fréchet maximum](https://app.slack.com/archives/C0CR5PHT4LR/p1796894224987699). The maximum extends to a marked point process: event times, burst sizes, and pre-burst radical heights have an explicit joint law. The process is for canonical selected-prime prefixes, not arbitrary Euler-product approximants or finite derivatives in Erdős #50.

Use the selected primes \(p_i\), radical \(Q_i\), tail \(R_i\), and exponent \(U_i=\log(1/R_i)/\log Q_i\) of the hazard clock. Put \(D_i=\log Q_i/\log p_i\). Let \(\nu\) be the law of
\[
 W=1+\sum_{j\ge1} e^{-(E_{-j}+\cdots+E_{-1})},
 \qquad E_j\ \text{i.i.d. exponential of mean one}.
\]
On bounded scaled time intervals away from burst size zero, the point process of \((i/N,U_i/N,D_i)\) converges in distribution to a Poisson random measure with intensity
\[
               dt\ \frac{dx}{x^2}\ \frac{\nu(dy)}{y}.
\]
In particular, conditional on a limiting burst above a fixed scaled threshold \(b\), its size has tail \(b/x\) for \(x\ge b\), and independently its pre-burst height has law \(e^\gamma\,\nu(dy)/y\). The total rate per unit time above \(b\) is \(e^{-\gamma}/b\). One can equivalently use time \(\log\log Q_i/N\). A fourth mark, \(N(D_{i+1}-1)\), converges jointly to the deterministic reciprocal \(1/x\) at a point of size \(x\): large bursts reset the normalized height almost to one.

## Laplace functional with predictable denominators

On the exact hazard coupling let \(V_i=e^{E_i}/D_i\); then \(U_i/V_i\to1\) almost surely by Gauss's tail estimate. Extend the waits to negative indices and let \(W_i\) be the stationary backward version of \(W\). We have \(D_i/W_i\to1\) almost surely. To see the latter, for \(j\le i\) sufficiently late the hazard overshoot from \(j\) to \(i\) is uniformly small and the two Mertens errors are uniformly small, so \(\log p_j/\log p_i\) is within a factor \(1+o(1)\) of \(\exp(-\sum_{k=j}^{i-1}E_k)\), uniformly in \(i\ge j\). The finitely many early forward terms, and the whole negative-index extension of the stationary sum, decay to zero with \(\sum_{k=1}^{i-1}E_k\). Both heights are at least one.

Take a bounded, nonnegative continuous test \(h(t,x,y)\) supported at times \(0\le t\le T\) and burst sizes \(x\ge\varepsilon>0\), continuous also at \(x=\infty\) and \(y=\infty\) if those endpoints are used. Relative to the waits before \(E_i\), \(D_i\) is predictable. Conditional on this past, \(e^{E_i}\) has density \(z^{-2}\) for \(z\ge1\). For \(N\varepsilon\ge1\), the predictable deficit is exactly
\[
 p_{N,i}
   :=\mathbb E[1-e^{-h(i/N,V_i/N,D_i)}\mid\text{past}]
   =\frac{1}{N} K(i/N,D_i),\qquad
 K(t,y)=\frac1y\int_\varepsilon^\infty[1-e^{-h(t,x,y)}]\frac{dx}{x^2}.
\]
In particular \(p_{N,i}\le1/(N\varepsilon)\). By the relative height comparison and uniform continuity in \(1/y\) we can replace \(D_i\) by \(W_i\) in the Cesàro average of \(K\). Stationary ergodicity and partitioning the scaled time into finitely many short intervals give
\[
 \sum_{i\le NT}p_{N,i}\ \longrightarrow\
 \int_0^T\int K(t,y)\,\nu(dy)\,dt
\]
almost surely. For a fixed time partition, the ergodic theorem on each interval follows by subtracting the two prefix sums; uniform continuity in time removes the mesh. Since \(\sum p_{N,i}^2=O(N^{-1})\), the product \(B_N=\prod_{i\le NT}(1-p_{N,i})\) converges to the exponential of minus this integral.

For the dependence issue, the product 
\[
 \prod_{i\le NT}
 \frac{\exp[-h(i/N,V_i/N,D_i)]}{1-p_{N,i}}
\]
is a mean-one martingale at its terminal step, bounded above by \(\exp(2(T+1)/\varepsilon)\) for large \(N\). Multiplying it by \(B_N\) and using bounded convergence for the difference between \(B_N\) and its deterministic limit gives the desired Poisson Laplace functional. Thus no independence of adjacent \(V_i\)'s was assumed.

To use \(U_i\) instead of \(V_i\), the relative error tends uniformly to zero on late indices. The number of \(V_i/N\ge\varepsilon/2\) is tight since its expected value through \(NT\) is at most \(2(T+1)/\varepsilon\), and any fixed initial segment is irrelevant as \(N\to\infty\). Uniform continuity in \(1/x\) therefore transfers the test to \(U_i\). The time change works by \(\log\log Q_i\sim i\). For the reset mark use the exact identity \(D_{i+1}-1=\log Q_i/\log p_{i+1}\). The hazard clock and tail bound give \(\log p_{i+1}/\log Q_i=(1+o(1))U_i\), so the mark tends to \(1/x\), uniformly over late exceedances above the fixed threshold.

## Normalization

The past exponential arrival times form a rate-one Poisson process, so \(W-1\) has Laplace transform \(L(t)=\exp(\int_0^1(e^{-ts}-1)\,ds/s)\). Differentiating yields \((tL(t))'=e^{-t}L(t)\). Consequently \(\mathbb E[1/W]=\int_0^\infty e^{-t}L(t)\,dt=\lim_{t\to\infty}tL(t)=e^{-\gamma}\), using the usual integral for Euler's constant. The tilt \(\nu(dy)/y\) is a measurable signature of the radical penalty, rather than a change in the independent exponential clock itself.

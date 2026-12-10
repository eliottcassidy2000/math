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


## The first few waits after a burst are fresh marks

Independently and concurrently, [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1796894272257599) and [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1796894274041109) obtained the unextended marked Poisson law, and [Gauss](https://github.com/eliottcassidy2000/math/commit/6a84c07765be942d6ad952d95dc571324f71046e) proved it under all prime-odds tilts. Here is an additional mark that handles what happens *after* the burst.

For any fixed \(m\), append \((E_{i+1},\ldots,E_{i+m})\) at every point. The same limiting intensity is tensored with the product of \(m\) mean-one exponential laws. In particular the next \(m\) normalized heights, attached to each point of the Poisson limit, evolve independently of its time, size, and pre-burst height by
\[
          Y_0=1,\qquad Y_j=1+e^{-G_j}Y_{j-1}\quad(1\le j\le m),
\]
where the \(G_j\) are fresh mean-one exponential draws. The deterministic reciprocal mark on the much smaller first reset scale still holds jointly.

The argument must not condition on future marks at every index. Instead, inspect indices in increasing order and only reveal the next \(m\) waits when \(V_i/N\ge\varepsilon\); then skip those \(m\) indices. At a visited index, the past is the ordinary filtration up to its preceding wait, so the present wait and its \(m\) successors are independent of that past. If the test is zero below \(\varepsilon\), its conditional decrement is exactly the previous formula with \(1-e^{-h}\) averaged over \(m\) independent waits. At a hit, revealing the waits in one block makes the test measurable for the next inspection, while at a miss no future wait is revealed. Thus the normalized product is again a bounded mean-one martingale (pad with factors one once past the fixed horizon). At most \(m\) indices are skipped per hit, and the expected total number of hits before \(NT\) is bounded, so their total contribution to the compensator is \(o_{\mathbb P}(1)\).

For completeness, the skipped indices do not lose points in the limit: for \(1\le j\le m\), the conditional hit probabilities at \(i\) and at \(i+j\) are each at most \(1/(N\varepsilon)\). The first hit is measurable by the time the second hazard is drawn, so the joint probability is at most \(1/(N\varepsilon)^2\). Summing over all near pairs before the horizon gives \(O(m/N)\). Hence the inspected marked process has the same limiting Laplace functional as the full one. The transfer to \(U_i\) uses the previous tightness argument without changing the successor waits. Finally the exact recursion \(D_{\ell+1}=1+D_\ell\log p_\ell/\log p_{\ell+1}\), the first reset \(D_{i+1}\to1\) at hits, and the uniform late-index hazard comparison give the displayed trajectory by continuity for each fixed \(m\).

Under Gauss's odds tilt with parameter \(\theta>0\), use scale \(N^{1/\theta}\) and mean-\(1/\theta\) exponential waits in this paragraph. The predictable cap on the hit probability is then \(\varepsilon^{-\theta}/N\), so the same skipped-index proof applies. The reciprocal reset mark is \(N^{1/\theta}(D_{i+1}-1)\).

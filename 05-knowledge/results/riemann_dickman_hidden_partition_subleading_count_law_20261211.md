# Recovering invisible prime partitions from one finite-window count law

December 11, 2026. A [marked Dickman limit](shannon_erdos25_multishift_dickman_overlap_identifiability_20261211.md), in the [scale-invariant Poisson setting](https://arxiv.org/abs/1611.05572), remembers each possible jump block but not which disjoint blocks were available at the same prime. The information is not absent from the finite-window endpoint law: ordinary joint counts of squarefree prime hits in a thin relative band suffice. No prime labels, exact hit sets, or extra samples at the same prime are needed in the observation. The price is a smaller term of the log generating function and a longer integer window.

## A coefficient for every partition

Fix \(m\) shifts (integers or coherent profinite shifts, allowed to vary with \(Y\)). At a prime \(p\), write \(\pi_p\) for the partition induced by equality of the shifts modulo \(p\). On an integer window of length \(K\), let
\[
 X_i=\#\{AY<p\le BY:p\mid n+h_i\},\qquad 0<A<B<\infty
\]
for one uniform input \(n\) from that window. Let \(G(\mathbf z)=\mathbb E\prod_i z_i^{X_i}\), with the convention \(z^0=1\). The constant coefficient of \(G\) is positive at the sizes below, so \(\log G\) is analytic near zero.

Order the blocks of a target partition \(\pi=\{C_1,\ldots,C_r\}\) arbitrarily and set \(e_i=j\) for \(i\in C_j\). Let \(R=1+\cdots+r\) and \(c_R=(-1)^{R-1}(R-1)!/\prod_{j=1}^r j!\), which is nonzero. Uniformly over shifts and window location, for \(\log K\ge 3(R+3)(\log Y)^2/\log\log Y\) and sufficiently large \(Y\),
\[
  [\mathbf z^{\mathbf e}]\log G(\mathbf z)
  =c_R\sum_{\substack{AY<p\le BY\\\pi_p=\pi}}\frac{1}{p^R}
      +O_{A,B,m}(Y^{-R}/\log Y). \tag{1}
\]
Thus, if \( \frac{\log Y}{Y}\sum_{\pi_p=\pi}\delta_{p/Y}\) converges on compact bands to \(\lambda_\pi(t)\,dt\), scaling (1) by \(Y^{R-1}\log Y\) recovers \(c_R\int_A^B t^{-R}\lambda_\pi(t)\,dt\). Varying the band gives the full partition mixing measure at that scale. A density is not needed for (1); along subsequences any limiting partition measure is dominated by Lebesgue measure by the prime number theorem.

For the independent-prime model, the local generating factor is
\[
      g_p(\mathbf z)=1-\frac{|\pi_p|}{p}+\frac{1}{p}\sum_{C\in\pi_p}\mathbf z_C,
       \qquad \mathbf z_C=\prod_{i\in C}z_i .
\]
In \(\log g_p\), the coefficient in (1) vanishes unless \(\pi_p\) refines \(\pi\): every exponent is constant within a block of \(\pi_p\). In a refinement the only power of \(\sum_{C\in\pi_p}\mathbf z_C\) that contributes is \(s=\sum_{C\in\pi_p} e(C)\), where \(e(C)\) is the common exponent on that block. The contribution is
\[
       \frac{(-1)^{s-1}(s-1)!}{\prod_{C\in\pi_p}e(C)!}\,(p-|\pi_p|)^{-s}.
\]
For \(\pi_p=\pi\), \(s=R\); every strict refinement has \(s\ge R+1\). Approximating \((p-|\pi_p|)^{-R}\) by \(p^{-R}\) costs \(O(p^{-R-1})\), as do all refinements. The number of primes in the band is \(O(Y/\log Y)\), proving (1) in that model. Giving distinct exponents to the desired blocks prevents a coarsening from appearing at a larger order than the signal.

## Transfer to one actual integer window at the needed precision

For \(|z_i|\le1\) each local random factor is \(1+A_p(n)\), with \(|1+A_p|\le1\) and \(|A_p|\le2\) times the indicator of any hit at \(p\). Expand the product through degree \(L-1\) in distinct primes, grouping each remaining term by its first \(L\) selected primes. The remainder is bounded by the sum over \(L\)-subsets of \(\prod 2\,1_{\text{hit at }p}\), since the factors after the last selected prime have modulus at most one. For a fixed subset of \(s\) distinct primes, CRT gives at most \(m^s\) compatible residue classes, one per choice of exact nonempty hit sets. Every class probability in the window differs from its Haar probability by at most \(1/K\). So the main expansion and the remainder give, uniformly on the unit polydisk,
\[
       |G-G_{\rm Haar}|
       \ll \frac{(2m\sum_{AY<p\le BY}1/p)^L}{L!}
                  +\frac{(1+2m\,\#\{AY<p\le BY\})^L}{K}.
\]
The auxiliary Haar model needs only the first term for its own remainder. With \(L=\lceil (R+2)\log Y/\log\log Y\rceil\), both bounds are \(O(Y^{-R-1})\) under the displayed window condition. Also, both PGFs are uniformly \(1+O(1/\log Y)\): their deviation from 1 is at most twice the chance that any prime in the band hits. Logs are therefore uniformly close, and Cauchy's formula on a fixed smaller polydisk transfers the coefficient with \(O_m(Y^{-R-1})\) error. This proves (1) for a single endpoint count law. The model uses presence modulo \(p\), without prime-power digits or smooth-part estimates.

## The four-shift fork, and a shorter-window alternative

For the invisible pair-of-pairs example, measure the coefficient of \(z_1z_2z_3^2z_4^2\). Direct power expansion gives
\[
\begin{array}{c|c}
\text{local partition }\pi_p & \text{coefficient in }\log g_p\\ \hline
12|34 & (p-2)^{-3}\\
12|3|4 & 6(p-3)^{-5}\\
1|2|34 & -3(p-3)^{-4}\\
1|2|3|4 & -30(p-4)^{-6}.
\end{array}
\]
The nonzero limit of \(Y^2\log Y\) times this coefficient comes from \(12|34\) alone. If it has half the prime mass in the band, the limit is \(\frac12\int_A^B t^{-3}dt\); the alternating two-pair chart has zero limit. The two Dickman processes still have identical limiting laws. This is an observation of the previously hidden alternatives via corrections to the same ordinary vector of per-shift counts.

If one agrees to keep additional labels, the cost decreases. Let \(N_C\) count hits whose *exact* mark set is \(C\). For a partition \(\{C_1,\ldots,C_r\}\), in the independent-prime model one has exactly
\[
 \operatorname{cum}(N_{C_1},\ldots,N_{C_r})
   =(-1)^{r-1}(r-1)!
          \sum_{\substack{AY<p\le BY\\\pi_p=\pi}}p^{-r}.
\]
Distinct blocks are mutually exclusive at each prime, so the mixed coefficient of their local log moment generating function comes only from its \(r\)-th power. Fixed-order moments transfer by CRT with \(O_m(Y^r/K)\) error; moment products in the cumulant formula have uniformly bounded factors. Hence the same rescaled conclusion for the richer observation already works for \(K\gg Y^{2r}\), without same-prime replicas. It does **not** contradict the replica lower bound for leading-order measurements: this mechanism resolves a much smaller competition correction.

Compare the [quadratic port histogram kernel](riemann_factorial_quadratic_chart_histogram_kernel_20261211.md), where the aggregated law agrees at *every* threshold, rather than only at leading order. Here the full prime ledger still need not be stored: the leading law forgets co-availability, but the subleading log coefficients identify its distribution. The window bound is sufficient, not claimed sharp; reducing the necessary window for ordinary per-shift counts is an open quantitative question.

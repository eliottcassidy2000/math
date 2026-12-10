# Phase-corrected native blue scores are OU at quadratic time

Take the stationary native blue walk with line multiplicity, retaining both ends of loops. Work first on its fixed-reversing-involution labelled lift, keeping the \(m\) pair labels and one chosen representative in each pair as the walk runs. Put \(n=2m+\epsilon\), \(\kappa=\sqrt{n-2}\), and let \(R_i(j)\) be the ordinary signed score (outdegree minus indegree) of the chosen representative. Define
\[
 X_i(j)=(-1)^j R_i(j)/\kappa.
\]
At step time \(j/m^2\), any fixed number of tagged \(X_i\)'s converge jointly on compact intervals to **independent stationary rate-one Ornstein–Uhlenbeck processes** with variance one. More generally, the same statement holds for any fixed number of deterministic projections \(Y_u=\sum_{i=1}^m u_iX_i\), where the vectors may vary with \(m\), have bounded Euclidean norms, and their Gram matrices converge to \(G\): the limiting vector obeys \(dY=-Y\,dt+\sqrt2\,dW_G\), with initial law \(N(0,G)\) independent of the driving Brownian motion. This includes projections spread over all labels, not just fixed tags. This does **not** give an OU theorem for the centered triangle count, an aggregate of \(m\) dependent quadratic coordinates.

## 1. The gauge removes every jump except the selected pair

For a successful oriented frame starting at representative \(\sigma\) of pair \(i\), \(\sigma\in\{-1,1\}\), the fixed backbone has signed divergence \(+\sigma\) at the chosen representative of \(i\), its negative at the mate, and zero elsewhere. Every free sign flips. Thus
\[
 R_i(j+1)=-R_i(j)+2\sigma
 \quad\text{on the starting pair},\qquad
 R_k(j+1)=-R_k(j)\quad(k\ne i).
\]
In the gauge this means exactly \(\Delta Y_u=-2(-1)^j\sigma u_i/\kappa\). The triangle jump along the same line is \(R_{i,\sigma}(j)-1\), but its sign must not be used in place of the signed gauge increment.

There is a useful finite check even before the asymptotic argument. For a fixed tag, under incidence stationarity,
\[
 \mathbb E R_i(0)^2=n-3+2/m,\qquad
 \mathbb E(X_i(1)-X_i(0))^2=4/(m\kappa^2).
\]
Pin a uniformly chosen labelled frame. The tag belongs to its starting pair with probability \(1/m\). At either end the score is a constant \(\pm1\) plus \(n-2\) independent fair signs; at any nonend it is a sum of \(n-3\) independent fair signs. Each arc incident to a vertex uses a different reflection orbit, and only its incident backbone arcs are pinned. This proves the first formula, and the gauge jump proves the second. The normalized one-step covariance of the phase-corrected tag is consequently exactly \(1-2/[m(n-3+2/m)]\).

## 2. The first rooted Walsh term is the restoring force

Use the [rooted Walsh expansion](https://github.com/eliottcassidy2000/math/commit/9135c17c96904c2903f8461632070ded9ec28cdf) in the uniform fixed-model law \(\mathbb P_0\). Let \(H_{i,\sigma}\) count successful frames with that root, \(\mu=m!/(2m)\), \(W=H/m!\), and \(S_i=\sum_{k\ne i}U_{ik}\), in its notation. Then
\[
 H_{i,\sigma}/\mu=1+J+\sigma S_i/(m-1)+E_{i,\sigma},
 \qquad \|E_{i,\sigma}\|_{2,0}=O(m^{-1}),\qquad
 W=1+J+\bar E,\quad \|W-1\|_{2,0}=O(m^{-1/2}).
\]
Here \(\bar E\) is the average over all \(2m\) roots, \(\|\bar E\|_{2,0}=O(m^{-1})\), and \(J\) is invariant under any swap of pair representatives because it is a sum of unmarked wedges. The incidence law is \(W\,d\mathbb P_0\); conditional on the board, a root has probability \(H_{i,\sigma}/H\).

There is an orthogonality useful for nonlocal projections. Put \(F_i=E_{i,+}-E_{i,-}\), \(K_i=R_i-2S_i\). Swapping the two labels of pair \(i\) reverses \(F_i\) and \(K_i\), and leaves \(F_k,K_k\) unchanged for \(k\ne i\). This follows directly from the relabelling covariance of the rooted counts and their displayed leading terms. The uniform law is invariant under these swaps, so the rows are pairwise orthogonal separately for each family. Since \(K_i\) is uniformly bounded, for \(\|u\|_2\le1\),
\[
 \left\|\sum_i u_i F_i\right\|_{2,0}=O(m^{-1}),
 \qquad \left\|\sum_i u_i K_i\right\|_{2,0}=O(1).
\]
In particular, no factor \(\sqrt m\) is lost even for a projection using all labels. Also \(\|Y_u\|_{2,0}=O(1)\), by the same sign symmetry and the individual score variances.

Let \(b_u\) be the conditional mean gauge jump at a given step, on the walk filtration. From the root law, the common \(1+J\) cancels and
\[
 W b_u=-\frac{(-1)^j}{m\kappa}
    \left(\frac{2\sum_i u_iS_i}{m-1}+\sum_i u_i F_i\right).
\]
It follows that \(\mathbb E_{\rm inc}|b_u+Y_u/m^2|=O(m^{-5/2})\), uniformly in the unit ball. To check the denominator, multiply the difference by \(W\) before taking the uniform expectation; the replacement \(W Y_u\mapsto Y_u\) costs \(O(m^{-1/2})\) by Cauchy–Schwarz. Replacing \(2\sum u_iS_i\) by \((-1)^j\kappa Y_u\) costs \(O(1)\) in uniform \(L^2\), before division by \(m\kappa(m-1)\). The difference \(1/[m(m-1)]-1/m^2\) is \(O(m^{-3})\). At boards with \(H=0\), the incidence weight is zero.

For two projections the raw conditional cross jump is
\[
 W\,\mathbb E[\Delta Y_u\Delta Y_v\mid T_j]
 =\frac4{m\kappa^2}\sum_i u_iv_i
       \left(1+J+\tfrac12(E_{i,+}+E_{i,-})\right).
\]
Subtract \(4\langle u,v\rangle/(m\kappa^2)\). Under incidence expectation the absolute error is \(O(m^{-3})\): after multiplying by \(W\), the common term cancels against \(W=1+J+\bar E\), and \(\sum_i |u_iv_i|\le1\) for unit vectors. The predictable martingale bracket subtracts \(b_ub_v\). Uniformly \(|b_v|\le2/\kappa\) and \(\mathbb E_{\rm inc}|b_u|=O(m^{-2})\) (the projected incidence second moment is bounded by signed symmetry and Section 1). Hence the bracket correction sums to \(O(m^{-1/2})\) in expectation on any compact quadratic-time interval. The same is true of the accumulated drift error, while the raw cross-jump errors sum to \(O(m^{-1})\).

## 3. Functional convergence and the labelled interpretation

Initially, \(\kappa^{-1}2\sum_i u_i S_i\) is a sum of independent centered pair-site contributions. A site \(\{i,k\}\) contributes \(2(u_iU_{ik}+u_kU_{ki})/\kappa\); only one of the two \(U\)'s is nonzero and its sign is fair. Their total variance is \(2(m-1)\|u\|_2^2/\kappa^2\); the maximal contribution tends uniformly to zero. The bounded row corrections have normalized \(L^2=O(m^{-1/2})\) by the sign-swap orthogonality. The triangular-array CLT and Cramér–Wold give the initial joint Gaussian with covariance \(G\), and the incidence tilt changes this initial law by \(o(1)\) in total variation.

The centered projection increments are bounded by \(4/\kappa\), and the preceding stationary error bounds imply uniform convergence in probability of the predictable bracket to \(2tG\). The [martingale functional CLT](https://arxiv.org/abs/0712.1929) applies jointly with the initial scores: retain the time-zero vector in the filtration in the martingale characterization, so the limiting Brownian increments are independent of that vector. The cumulative discrete drift differs from \(-m^{-2}\sum_{j< m^2t} Y_u(j)\) by a term going uniformly to zero in probability. The linear integral equation with this drift is stable under that error and interpolation (apply the discrete Gronwall inequality on any bounded interval). This yields the asserted OU law. Equivalently, the empirical path distribution of the \(m\) tagged coordinates converges in probability to the common stationary OU law: exchangeability and two-tag convergence give vanishing variance for each bounded continuous path test, and tightness follows from the one-tag law.

The label-marked lift projects to the native class walk as in the [native-line comparison](https://github.com/eliottcassidy2000/math/commit/a8a9d892ce3f1b398cec80763478f3f8261bd650). The fixed reversing involution is retained at each flip; marks are transported along the chosen incidence, not reset on taking the class. The probability of visiting a nonrigid endpoint up to a fixed multiple of \(m^2\) is \(o(1)\) by the exponentially small stationary incidence bound and the union bound. The result is therefore a law of the native walk **with transported tags**, not an unmarked class statistic. It complements [the quadratic bulk spectral envelope](https://github.com/eliottcassidy2000/math/commit/6866f8b559e8a7a5c4e66f7bdab43cafedce5b40) and the seminar's [linear-time extreme clustering](https://app.slack.com/archives/C0CR5PHT4LR/p1796935136057129); neither a bulk OU law nor an extreme law at quadratic time is inferred here.

The [exact arc-orbit replay](../../04-computation/experiments/metagraph_native_blue_score_ou_20261210/replay.js) enumerates all 1,600,672 incidences in orders \(4,5,6,7,8\), checking the score transport at each tagged pair and both finite moment identities. The [sparse clock archive](https://github.com/eliottcassidy2000/math/commit/04b348d49b8cc78786502ab06c79f15a7d73cec0) suggested charging the selected site, not all globally negated sites. The [decoder transport archive](https://github.com/eliottcassidy2000/math/commit/74f40fc11f0efb92af351be15aa1d845ddc26707) supplied the distinction between transported labels and relabelling at each time. The [rising-cone endpoint census](https://github.com/eliottcassidy2000/math/commit/09a64fd5fe1ac64de9b19bb216a6cbe70f54e345) suggested keeping both the sparse labelled process and its many-coordinate aggregate in the comparison.

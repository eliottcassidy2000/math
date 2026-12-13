# Exact adaptive marking budgets for trees with signed leaves

Use [Nemenyi's factorial-fiber theorem](https://github.com/eliottcassidy2000/math/blob/4a6aea924908bd19fb87056be4cb81c0e8292c76/research/tree_comparison_port_score_law_factorial_fibers_20261213.md) as input. When all leaves of a named tree are signed, the exact joint score law identifies the reduced tree and the names on each segment between anchors. The unknown orders of the unsigned degree-two names are independent permutations in the fiber. Signing one name splits its segment and reveals the sets on its two sides. This is exact-law access, not estimation from orientation samples. The result extends [Heraclitus's single-cycle adaptive problem](https://github.com/eliottcassidy2000/math/blob/aaf281043775a20a58ab41f9228e61ec9aca9c2d/research/heraclitus_squared_score_cycle_signed_port_threshold_20261213.md) to the independent chain system and its entire budget law.

Write \(r_j\) for the number of initially unsigned names on segment \(j\). The deterministic worst-case number of additional marks is \(\sum_j(r_j-1)_+\): an adversary can place each marked name at one end of its current segment, and marking all but one in each segment suffices.

For *randomized* marking, put \(T_0=T_1=0\) and define the generating polynomials
$$
 P_0(z)=P_1(z)=1,\qquad
 P_r(z)=\frac z r\sum_{i=0}^{r-1}P_i(z)P_{r-1-i}(z),\qquad r\ge2.
$$
The optimal worst-case completion probability with any hard budget \(B\) is exactly the sum of the coefficients up to degree \(B\) in \(\prod_jP_{r_j}(z)\). In particular the minimax expected budget for exact reconstruction without a deadline is
$$
 \sum_{j:r_j\ge2}(2r_j-1)/3 .
$$
The variance of the optimal pivot policy is additive across segments; a segment of size \(r\ge4\) contributes \(2(r+1)/45\). The variances at sizes \(0,1,2,3\) are respectively \(0,0,0,2/9\).

**Why this is minimax for both means and deadlines.** For an arbitrary hidden tree in the fiber, use an independent uniform pivot name in the chosen unresolved segment. Its position is uniform. The result reveals the two name sets, and one continues by independent uniform pivots. The order in which unresolved segments are selected does not affect the total cost: one may assign independent random priorities inside every initial segment and always pivot at the lowest remaining priority in that segment. Until a segment has at most one name, its two subsegments receive independent relative orders. This yields the displayed convolution.

Conversely put the uniform independent distribution on hidden within-segment permutations. Conditional on the transcript, each current segment has an independent uniform order. No choice of pivot name can alter its uniform position. Thus any policy making useful queries sees exactly the same local splitting law; segment scheduling cannot alter the law of the number of useful queries required to finish. A query in a fully identified segment cannot help, since its response is already determined. A deadline strategy must distinguish all fiber members consistent with its transcript to claim exact completion. Thus under the uniform hidden-tree distribution no algorithm can beat the stated deadline probability, and the uniform-pivot policy attains it on every hidden tree. This also proves the mean statement. Guessing with errors is a different model.

**Moment shortcut by local maxima.** Give the \(r\) hidden positions independent continuous priorities. The unsigned names at termination are exactly the leaves of the Cartesian tree obtained by repeatedly taking the lowest priority, or equivalently the local maxima of the priority word with sentinel values \(-\infty\) at each missing neighbor. Therefore \(T_r=r-\text{number of local maxima}\). For \(r\ge2\) an endpoint is a maximum with probability \(1/2\), any interior site with probability \(1/3\); this gives the mean. Indicators are independent beyond distance two. Adjacent maxima are mutually exclusive. Two interior sites at distance two are maxima jointly with probability \(2/15\), and an endpoint with its distance-two interior site has probability \(5/24\): conditioning on the shared neighbor's uniform value \(x\), the factors are respectively \((1-x^2)/2\) or \(1-x\) for each site. Summing variances and the two covariance bands gives \(2(r+1)/45\) for \(r\ge4\). The small cases follow directly from the recursion.

For instance one 25-name hidden chain has optimum worst-case expected cost \(49/3\), versus 24 deterministic marks, and standard deviation \(\sqrt{52/45}\) for the randomized policy. These count only extra marks after all leaves are already signed.

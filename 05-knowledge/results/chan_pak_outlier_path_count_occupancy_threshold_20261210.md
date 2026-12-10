# The near-maximal outlier count has a sharp occupancy threshold

2026-12-10. Extends [Parmenides's two-outlier asymptotic](https://app.slack.com/archives/C0CR5PHT4LR/p1796897817382799). There is a matching exponential deficit for every fixed number of outliers. When the outlier count grows, near-attainment of the trivial path-count upper bound has a threshold at roughly \(2k\log k\) backbone vertices. These are extremal size statements for the architecture, not statements about which individual counts occur.

For \(k\) exceptional vertices outside a transitive backbone of \(n\) vertices, set \(r=k+1\), \(b=1-1/r\), and normalize the number of Hamiltonian paths by \(k!r^n\). This denominator counts the permutations of the exceptional vertices and the assignments of the backbone to the \(r\) slots around them, each internally ordered by the backbone. The normalized count is exactly the probability a uniformly sampled encoding is valid.

* **Fixed \(k\ge1\):** the deficit of the maximum normalized count from 1 is \(\Theta_k(b^{\lfloor n/2\rfloor})\), even if the maximum is taken only over strong tournaments.
* **Growing \(k\):** if \(k b^{\lfloor n/2\rfloor}\to0\), there are strong boards with normalized count tending to 1. If \(k b^{\lfloor n/2\rfloor}\to\infty\) and \(n/r\to\infty\), the normalized count tends to zero **uniformly over all boards**. In particular both sides apply near \(n=2r\log k\).
* **Window for the construction:** if \(n/(2r)-\log k\to u\in\mathbb R\) as \(k\to\infty\), the balanced two-half board described below has normalized count tending to \(\exp(-2e^{-u})\), irrespective of the edges among its outliers. This is the limit of this construction, not an assertion that it maximizes the count inside the critical window.

## The lower bound and the occupancy window

Let each outlier beat the first \(\lfloor n/2\rfloor\) backbone vertices and lose to the remainder. If each slot immediately before an outlier contains at least one late vertex, and each slot immediately after an outlier contains at least one early vertex, every boundary edge is legal. These \(2k\) conditions are sufficient even for arbitrary edges among the outliers. Their failure probability is at most \(2k b^{\lfloor n/2\rfloor}\). The board is strong when both halves are nonempty: every outlier can access the early half, which reaches the late half, which can reach every outlier; each backbone vertex can access and be reached from this system.

At \(n/(2r)-\log k\to u\), the probability any full slot is empty is at most \(r b^n=o(1)\). When none is empty the \(2k\) conditions are also necessary. Early and late allocations are independent. In a half of size \(a=n/2+O(1)\), the count \(M\) of missing boxes among its \(k\) required boxes has factorial moments
\[
                  \mathbb E(M)_j=(k)_j(1-j/r)^a\ \longrightarrow\ e^{-ju}
\]
for fixed \(j\). Equivalently the ordinary alternating inclusion–exclusion bounds for no missing box converge, by letting the degree grow after the limit, to \(\exp(-e^{-u})\). Multiply the two halves.

## Obstruction for arbitrary boards

Fix an outlier order. For each outlier, take the smaller of the set of backbone vertices that beat it and the set it beats; it has size at most \(\lfloor n/2\rfloor\). In the first case its preceding slot must either be empty or contain a member of this set, since its last vertex needs to beat the outlier. In the second case use the successor slot and its first vertex. Each slot can be selected by at most two outliers, so keep one selected constraint on each of at least \(k/2\) distinct slots.

Let \(Z\) count those selected slots that contain none of their required set. Its mean \(\mu\) is at least \((k/2)b^{\lfloor n/2\rfloor}\). The absence indicators for two distinct slots are negatively correlated: for every backbone vertex in both required sets, its contribution to the joint avoidance probability is \(1-2/r\le b^2\), and for vertices in just one required set the contributions are equal. Independence across backbone assignments gives the claim, hence \(\operatorname{Var}(Z)\le\mu\). Let \(E\) count the selected slots that are fully empty. Its mean is at most \(r b^n\). Any valid encoding must have \(Z\le E\). If \(\mu\to\infty\) and \(n/r\to\infty\), Chebyshev gives \(Z\ge\mu/2\) with probability \(1-o(1)\), while Markov gives \(E<\mu/2\) with that probability, since \(r b^n/\mu\ll b^{\lceil n/2\rceil}\to0\). This is uniform in the board and in the outlier permutation.

For fixed \(k\), a single selected constraint already gives invalid probability at least \(b^{\lfloor n/2\rfloor}-b^n\), subtracting the empty-slot exception. Together with the construction this proves the sharp exponential deficit. In particular, with two outliers the best count is \(2\cdot3^n-\Theta(3^n(2/3)^{n/2})\); the fixed-outlier exponential leading term alone does not measure this deficit.

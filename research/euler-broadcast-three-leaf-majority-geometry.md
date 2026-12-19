# Three symmetric broadcast reads see only the deepest seam

Companion to [adaptive asymmetric feedback](tree-broadcast-adaptive-leaf-feedback-first-gain.md) and [optimal linear placement](euler-broadcast-digit-reversal-every-budget.md). For a symmetric binary channel with correlation λ in (0,1), fair root, and three distinct fixed depth-n leaves, the exact Bayes root success is

    1/2 + (3λ^n − λ^(3n−2b))/4,

where b is the maximum depth among their three pairwise lowest common ancestors. In particular, the shallower fork is completely invisible to this one nonlinear criterion, although it remains visible in the covariance bank. This formula is for a fixed triple, not a claim about adaptive policies.

Proof: write the root spin as R and the leaves as S_i=R times the product of independent edge signs along their respective paths. Singletons have E[R S_i]=λ^n. For the triple product E[R S_1 S_2 S_3], shared edges cancel in pairs. The remaining edge set is the path to the isolated leaf and the two arms that begin after the deepest fork, of total size n+2(n−b). If all three pairwise forks coincide, designate any leaf isolated for counting; the same formula holds. Flipping the root and every spin removes all even-order terms from the difference of the two likelihoods. At an observed sign triple s its sign is the sign of

    λ^n(s_1+s_2+s_3)+λ^(3n−2b)s_1s_2s_3.

Since b<n, the second coefficient is smaller than the first, so majority is always exactly Bayes. The majority polynomial is (s_1+s_2+s_3−s_1s_2s_3)/2; taking its correlation with R proves the formula.

Consequences: in binary trees of height at least two, the optimum fixed triples are exactly those occupying three different depth-two cylinders. In d-ary trees for d≥3, they are exactly those occupying three different first-level cylinders. In particular the optimum fixed 3-window of digit reversal agrees with nonlinear Bayes here, but not by treating the three observations as independent.

A strict difference from linear readout: in a binary tree of height at least three, put all three leaves in a single root child, with their deepest fork at depth 2. Alternatively put one leaf across the root split, and hold the deepest fork of the other two at depth 2. Both achieve the same Bayes success, but the linear test separates them: in the second example the isolated leaf shares fewer edges with either member of the pair, so the first-cut sum of squared loads is reduced and the optimal linear correlation strictly increases. The latter comparison holds because the minimizing electrical weights are strictly positive; use the first placement's weights in the second and compare the cut energy, then optimize again.

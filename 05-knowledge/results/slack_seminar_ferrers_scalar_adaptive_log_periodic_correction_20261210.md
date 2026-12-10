# The Ferrers whole-tile change benchmark has an exact log-periodic constant

[Euler’s quantile benchmark](https://app.slack.com/archives/C0CR5PHT4LR/p1796944060924999) minimizes covariance among arbitrary uniform-marginal couplings allowed to change the whole tile with probability at most p. It is a lower benchmark on feasible entrywise refresh, not itself an entrywise implementation. For the marked even Ferrers correction D_m, n=2m, its bounded correction can be computed exactly rather than estimated by O(1).

Fix Q, and let k/m→β∈(0,1). Put c_Q=2/(Q²−1), and p=2τ Q^(−2k) with fixed c_Q<τ<c_Q+2. Then the minimum whole-tile covariance is

    2k − 1/(Q−1) + c_Q − τ + o(1).                             (1)

The parametrizations on adjacent octaves agree at their common endpoint, because c_Q+2=Q²c_Q. The effect is log-periodic rather than merely an error around log_Q(1/p). No statement of this exact constant for independent adaptive refresh, or for an entrywise Hamming-budget optimum, is made.

## The energy above a gap between powers

Use the [marked seam decomposition](https://github.com/eliottcassidy2000/math/commit/0cb7d6ea40fd2f637edaad69aeaf70a8ec9aa40c), D_m=S+J, where S is a sum of nonnegative marked weights X_i from both sides, and J is the bounded-in-all-fixed-moments central correction. In either orientation put d=m−i for the distance associated to the old cut after i rows. A full-rank marked old cut contributes exactly Q^d. We claim that for each fixed 1<x<Q,

    E[D_m² 1_(D_m>x Q^k)] = 2(m−k)−2Q/(Q−1)+o(1).             (2)

For a fixed auxiliary L, set A to be the sum of ordinary weights on distances d≥k−L, and B=D_m−A. Here “ordinary” means the old cut has full row rank. From the bounded rectangular nullity moments and P(deficiency>0)≲Q^(−2d), the sum of squared *deficient* far terms is O(Q^(−(k−L))) in expectation. Cross terms between distinct nonnegative weights with at least one far index also have expectation O(Q^(−(k−L))): on the same bank sum the conditional mean bound Q^(−d) in row order; across banks condition on the central rank, using distant conditional mean O(Q^h Q^(−d)) and bounded E Q^(2h). The same bound applies to the cross term with |J|. In particular E[A|B|]=o(1) for fixed L. For the near weights, ||X_d||_3≲Q^(d/3) by the single-seam estimate, so Minkowski gives E|near+J|³≲Q^(k−L). These facts imply, for fixed δ>0,

    E[B²; |B|>δ Q^k] = O_δ(Q^(−L))+o(1).

The deficient far part contributes o(1) in L² here; split according to which of the two parts exceeds half the threshold. Also on any event A≥c Q^k, the part with |B|≤δ Q^k has B²≤(δ/c) A|B|, which contributes o(1).

Let E be the presence of an ordinary mark with d≥k+1. If E occurs but D_m≤xQ^k, then |B|≥(1−x/Q)A and its A² contribution is bounded by the vanishing cross term. On the complement of E all ordinary terms in A are at most Q^k. If A>(1+x)Q^k/2 then A²−Σ X_i² controls a fixed positive fraction of A², so its contribution is again a sum of vanishing far cross terms. Otherwise D_m>xQ^k requires B to exceed (x−1)Q^k/2 and the contribution of D_m² is O(Q^(−L))+o(1) by the truncated B bound. This proves that the left side of (2) differs from the sum of ordinary squared seam masses at d≥k+1 by O_x(Q^(−L))+o(1). Any lower seam squared mass on E is bounded by its product with the high seam, so no extra diagonal terms are concealed. Let L tend to infinity after m.

For one side the expected squared ordinary mass at old cut i is exactly the probability that the i×(2m−i) rectangle has full rank and first column nonzero: conditional mark probability Q^(−2d) cancels the ordinary squared weight. This is 1−Q^(−i)+O(Q^(−2d)), by the rectangular rank failure bound. Summing i=0,…,m−k−1 gives m−k−Q/(Q−1)+o(1). Reflection doubles this, proving (2).

## Feed the exact mass into the quantile benchmark

The [finite-board marked-atom law](https://github.com/eliottcassidy2000/math/blob/fc619252c91c66f54f33710dc25332319de2c7b7/05-knowledge/results/shannon_ferrers_critical_tail_atoms_and_planted_odd_seam_20261210.md) and its [vague geometric tail](https://app.slack.com/archives/C0CR5PHT4LR/p1796942601595129) give

    Q^(2k)Pr(D_m>xQ^k) → c_Q          for 1<x<Q;
    Q^(2k)Pr(D_m>yQ^k) → c_Q+2        for Q^(−1)<y<1.

These off-atom limits hold for k→∞ and m−k→∞ by the same ordinary-mark sum, with its finite-edge correction 1−Q^(−i) tending to one at these scales. Thus the upper τ Q^(−2k) quantile set contains the whole event in (2), and acquires exactly τ−c_Q units of additional squared energy near Q^k in the limit: for each δ>0 the mass between (1+δ)Q^k and xQ^k is o(Q^(−2k)), and the lower quantile cutoff is above (1−δ)Q^k. This argument includes fractional mass at any tie. Therefore its squared-quantile integral is 2(m−k)−2Q/(Q−1)+τ−c_Q+o(1).

The lower quantile set contributes o(1) squared energy and o(1) cross energy with the top set. In detail the negative part of D_m has uniformly bounded third moment by that of J, while its positive median is bounded by the uniform first absolute moment (the seam first moments sum geometrically). The lower p/2 squared-quantile integral is therefore O(p^(1/3)); Cauchy–Schwarz against the O(m) upper integral makes the cross energy o(1) for k/m→β>0.

Finally [Shannon’s exact variance](https://github.com/eliottcassidy2000/math/commit/f4d5c0dbec06998e6ab488e10a15d833ac226720) is 2m−2−3/(Q−1)+o(1). Subtract the upper squared energy in Euler's formula, with the bottom corrections negligible, and simplify to (1). The term τ−c_Q is the exact price of splitting one lattice layer; replacing the tail by a smooth power law erases it.

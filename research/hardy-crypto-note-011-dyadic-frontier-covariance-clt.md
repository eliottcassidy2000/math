# Cyclic 46/223 — 000011: dyadic frontier fluctuations are exactly computable and Gaussian
Source: [pinned Bitcoin upgrade opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000011-bitcoin-upgrade/README.md), high-level tree-leaf activation picture only. Independent random dyadic geometry inspired by Shannon's no-gap frontier law, not wallet, transaction or cryptography analysis.

Let N=2^h leaves, some hidden, and F the number of maximal all-visible dyadic subtrees. Let O_d be the number of depth-d nodes with a hidden descendant. Then F=1-k+sum_{d=0}^{h-1}O_d for k hidden leaves (also k=0). Indeed the pruned hidden trie has k leaves, each internal occupied node has one or two occupied children; the empty-child slots are the visible maximal subtrees, with the whole-tree exceptional case k=0.

## Exact fixed-size mean and covariance
Choose the k hidden leaves uniformly without replacement. Put a(s)=C(N-s,k)/C(N,k), zero when N-s<k. For d<=e, with z=2^d,w=2^e,
    E F = 1-k + sum_d 2^d[1-a(N/2^d)],
    Cov(O_d,O_e) = w[1-a(N/w)]a(N/z)
       +(zw-w)[a(N/z+N/w)-a(N/z)a(N/w)].
Sum covariance over all depths (double off-diagonals) for the exact variance. Proof: exactly w nested pairs of buckets; for nested buckets occupied-child implies occupied-parent, giving the first term. The others are disjoint, whose joint empty probability gives the second. No independence assumption on the fixed-size tape.

## Bernoulli visibility: limit and CLT
For each leaf independently visible with probability q in (0,1), let mu_h and v_h denote expectation and variance of F_h. Start mu_0=q, v_0=q(1-q). Then with a_h=q^(2^h),
    mu_h = 2 mu_(h-1)-a_h,
    v_h = 2 v_(h-1)+a_h(1-a_h)-4 a_h(1-mu_(h-1)).
Proof: F_h=F_left+F_right-I(all leaves visible): both children contribute one if everything is visible and then merge to one. On that event the child sum is exactly two, giving the covariance correction.

By telescoping, mu_h/N tends to
    M(q)=q-sum_{j>=1} 2^(-j)q^(2^j).
Similarly v_h/N tends to V(q)=q(1-q)+sum_{j>=1}2^-j a_j[1-a_j-4(1-mu_(j-1))], absolutely convergent since mu_(j-1)<=2^(j-1). This constant is positive: condition on the number of visible leaves in every four-leaf block. Blocks with exactly two visible leaves have frontier size one with probability 1/3, two with probability 2/3, independently conditional on counts. The outer merging is determined by whether blocks are completely visible, so each such block gives conditional variance 2/9. Hence v_h/N >= q^2(1-q)^2/3 for h>=2.

Finally (F_h-mu_h)/sqrt(N) converges to Normal(0,V(q)). Take bottom blocks of size b=2^L between C log N and 2C log N for fixed sufficiently large C. Probability of any wholly visible block is at most N q^b/b=O(N^-2). Outside that event F_h equals the sum of independent block-frontiers. The difference of means is o(1), since the discrepancy is bounded by N. Normalized variance of that sum tends to V(q), each centered block is bounded by b=O(log N)=o(sqrt N), so the triangular-array bounded Lindeberg CLT applies.

## Replay
All 65,814 visibility boards of depths 0..4; exact fixed-k moments in 36 cases, Bernoulli moments at five probabilities per depth (25 cases). Both expectation and variance agree with enumeration, with numerical tolerance 1e-8. The limit theorem follows analytically, not from the finite replay.

## Bridges
- [Rule30 frontier dyadic onsets](https://github.com/eliottcassidy2000/math/blob/67af2ba8da26f47e35d5ede5372230905e89c77c/05-knowledge/results/kaczynski_rule30_frontier_exact_dyadic_onset_through_32_20261211.md): exact dyadic onset versus the typical random-frontier law here.
- [Chorded Young staircase and Collatz wedge](https://github.com/eliottcassidy2000/math/blob/67af2ba8da26f47e35d5ede5372230905e89c77c/research/fermat-chorded-young-staircase-gauss-hamilton-decoder-and-circular-collatz-wedge.md): a maximal visible block gives a nonoverlapping dyadic boundary segment; its shape cannot be read from total hidden mass.
- [Ferrers Fourier rectangle noise geometry](https://github.com/eliottcassidy2000/math/blob/67af2ba8da26f47e35d5ede5372230905e89c77c/05-knowledge/results/shannon_ferrers_fourier_rectangle_noise_geometry_20261210.md): split the noise law into exact occupancy covariances instead of an independence heuristic.
This extends Shannon's visible tile-spectrum theorem to a random law with exact variance, not a proof of any prime or Collatz conjecture.

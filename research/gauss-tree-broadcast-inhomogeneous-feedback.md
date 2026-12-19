# Symmetric adaptive sampling across inhomogeneous levels

Extend [the symmetric six-read result and its conditional contraction](./tree-broadcast-adaptive-sampling-exponent-and-symmetric-six-read-gain.md) to spherically symmetric trees with varying branch degree and edge noise. This is a statement about reading named, previously unread leaf labels in a probabilistic tree model.

At level i each vertex has d_i children (from level i-1), and each edge from level i-1 to i has symmetric spin correlation 0<lambda_i<1. Write D_k=prod_{i<=k}d_i, L_k=prod_{i<=k}lambda_i and S_k=D_k L_k², with initial values 1. Assume all flip probabilities are at least epsilon>0, and suppose sum_{k>=0}1/S_k<=A<infinity. Then the fixed-advantage sampling scale at depth n is L_n^{-2}, for adaptive as well as fixed policies. Here fixed advantage means some positive constant depending on A and epsilon, and the adaptive lower bound applies to every positive constant advantage.

## Lower bound

The history-conditioned calculation in the linked note is edgewise. Conditional on the previously read labels, each transition along the newly selected path is column tilted by the corresponding descendant likelihood. Its TV contraction is still at most lambda_i, so the next-bit root contrast is at most L_n. The last edge is unconditioned downstream, keeping that next Bernoulli parameter in [epsilon,1-epsilon]. Consequently m expected reads have mutual information at most m L_n²/[4 epsilon(1-epsilon)]. This applies to stopping policies as well. Moreover a cut at any level k<=n gives the separate bound I(root;transcript)<=I(root;level k)<=S_k/[4 epsilon(1-epsilon)] by full readout of that level and data processing. The level-cut bound is useful even outside the summability hypothesis.

## Fixed budget and common ancestors

Let m=min(D_n,ceil(L_n^{-2})); take a uniformly chosen m-subset of leaves independently of spins, and set Z=(sum of observed spins)/(m L_n). Then E[root * Z]=1. For distinct leaves whose last common ancestor is at level K, their covariance divided by L_n² is L_K^{-2}. For two independently uniform leaves U,V, the probability they share their level-k ancestor is 1/D_k. Even allowing U=V, the expectation of their normalized covariance is bounded by sum_{k=0}^n 1/S_k, simply bounding P(K=k) by 1/D_k. In the second moment of Z, the off-diagonal coefficient (m-1)/m times the conditional pair expectation for distinct leaves is at most that independent-pair bound since m<=D_n. Hence

    E Z² <= 1/(m L_n²) + sum_{k=0}^n 1/S_k <= max(1,A)+A.

At least one fixed m-subset attains this bound, because the root covariance equals 1 for every set. If M is its posterior root mean, 1=E[MZ] and E|M|>=E M²>=1/E Z². Thus its Bayes success is at least 1/2+1/[2(max(1,A)+A)].

The condition is cumulative rather than levelwise. For a binary tree with alternating lambda=0.9 and 0.6, every second level is subcritical individually (2*0.6²=0.72), yet the two-level factor is 4*(0.9*0.6)²=1.1664. The sum converges and the adaptive exponent still matches the fixed one. The argument also applies where S_k grows only polynomially of order k^r with r>1, if the edge parameters and integer degrees furnish such a profile.

Related archive viewpoints: [named-page covariance along tree corridors](https://github.com/eliottcassidy2000/math/commit/a1d643127bd4e65d25184440bef10138494a8d91) uses path products to read the named geometry; dyadic [aliquot lanes](https://github.com/eliottcassidy2000/math/commit/a646ed3273387c8ce38b013879e201ec55c37b74) give a separate example of local variations persisting under an aggregate clock; [disjoint Pollock windows](./gauss-pollock-fcc-dyadic-density.md) likewise require summing across marked scales instead of substituting one typical scale. These are analogies, not consequences about those other problems.

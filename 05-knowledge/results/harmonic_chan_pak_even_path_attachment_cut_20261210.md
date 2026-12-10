# An arbitrary new vertex reads a positive cut of even-path weights

December 10, 2026. [Euler's quadratic response](https://app.slack.com/archives/C0CR5PHT4LR/p1796897241365589) finds all induced one-vertex near-doubling children. The [Grinberg–Stanley Rédei–Berge expansion](https://arxiv.org/abs/2307.05569) rewrites the same response as a **pure nonnegative weighted directed cut**. This gives an exact geometric target, and explains which orientation information every attachment necessarily forgets.

For i≠j in a tournament T put
    D_ij = sum_(P: i→…→j directed simple path, |V(P)| even)
                H(T−V(P)),
with H(empty)=1. In an attachment write S for the old vertices beaten by the new vertex z. Then
    H(T+z) = H(T) + 2 sum_(i∈S, j∉S) D_ij.
Indeed in the positive odd-cycle expansion, all collections omitting z contribute H(T). Every collection containing z has one directed odd cycle through z. Cut this cycle at z to obtain an even-vertex directed i-to-j path with i∈S and j∉S; the other cycles give exactly H(T−V(P)), and the cycle through z contributes the factor 2. This gives an exact positive cut, not just a difference of terms related by insertions. In particular an arc i→j contributes at least H(T−{i,j}) to D_ij, from its two-vertex path.

The two desired near-doubling values now correspond to directed-cut weights (H−1)/2 and (H+1)/2. If the attachments are required to be complements, their combined undirected cut weight must be H and the outgoing minus incoming imbalance must be ±1. This is a restriction for complementary children, not a necessary condition for arbitrary children.

## Exactly what the attachment experiment sees

For a general nonnegative weight board D, the cut function determines all row sums from singleton cuts and every symmetric weight D_ij+D_ji from the difference between the two singleton cuts and the corresponding pair cut. Conversely these data reconstruct every cut: sum the rows over S and subtract the symmetric weights of edges with both ends in S. Thus two directed weight boards have identical attachment response exactly if their difference is a zero-row-sum skew matrix. That is the circulation space in the [reference-free tournament precision comparison](harmonic_reference_free_tournament_precision_hodge_20261210.md); this experiment sees the complementary divergence and undirected weights, not the circulation.

For uniformly random independent signs y_i=1 on S and −1 outside, let s_i be the outgoing minus incoming D-weight and w_ij=D_ij+D_ji. The exact mean and variance are
    E H(T+z) = H(T)+(1/2)sum_ij D_ij = H(T)/2 + F_T(2)/4,
    Var H(T+z) = (1/4)[sum_i s_i² + sum_(i<j) w_ij²].
The first equality reads independent crossing probabilities. For the second form of the mean, sum over all attachments by splitting a spanning path at z into its two ordered subpaths: an empty side has just one constrained old neighbor and costs a factor one half, whereas both nonempty sides cost a factor one quarter. For the variance expand the pure cut in the orthogonal sign characters of degrees one and two. Thus the second moment reads the same undirected quadratic data and divergence the whole attachment experiment uses.

## A changed old arc has the opposite parity of witness

If an old edge i→j is reversed, the difference in H is twice the contest between directed odd-vertex paths from i to j and from j to i, each weighted by H of the complement. In this statement discard paths of fewer than three vertices and compute them without the flipped edge. Indeed one odd cycle containing that edge is removed or added. Deleting the edge leaves an odd-vertex path in the opposite orientation; because the endpoints are i,j and the path is simple with length at least two edges, the flipped edge cannot itself occur. New vertex attachment is therefore a cut of **even-vertex path** weights, whereas old comparison repair uses **odd-vertex path** weights.

These are structural constraints on the attachment and repair search, not a claim that either consecutive cut target always occurs.

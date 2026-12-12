# Tournament apex degree: exact second moments after fixing the slice

This refines the [cut-and-charge reader](hadamard_marked_apex_cut_charge_contact_degree_20261212.md) and the seminar's exact mean recursion. For one apex F(B)=H+cut_w(B)+l(B), with l(V)=0. Fix |B|=k and sample B uniformly. Work with n≥4; degrees here mean weighted degrees in the nonnegative integer cut graph, not outdegrees of the tournament.

Let μ be the mean weight over unordered pairs, d_i=∑_{j≠i}w_ij, and define u_i=(d_i−(n−1)μ)/(n−2). Then ∑u_i=0 and

    w_ij = μ+u_i+u_j+z_ij,   ∑_{j≠i}z_ij=0.

The exact mean on the slice is H+μ k(n−k). The centered value splits orthogonally:

    F(B)−E F = ∑_{i∈B} [l_i+(n−2k)u_i] − 2∑_{i<j∈B} z_ij.

The first part sees the distinguished vertex charges and degree corrections; the second sees pair geometry after removing the row sums. Explicitly put

    A = k(n−k)/(n(n−1)),
    D = k(k−1)(n−k)(n−k−1)/(n(n−1)(n−2)(n−3)).

Then

    Var(F) = A∑_i (l_i+(n−2k)u_i)^2 + 4D∑_{i<j}z_ij^2.
    Cov(cut_w(B), l(B)) = A (n−2k) ∑_i u_i l_i.

Proof: a zero-sum linear form restricted to the slice has variance A times its squared norm. Its mixed moment with the z term is zero because the coefficients for summands sharing an endpoint and for disjoint summands both sum to zero, by the row-sum condition. If p_r=(k)_r/(n)_r, the square of the z term has expectation (p_2−2p_3+p_4)∑z²: products at a common vertex sum to −∑z², and products on disjoint pairs sum to (1/2)∑z². Simplifying the coefficient gives D.

Thus at exactly half degree the absolute center and the signed repair charge have zero covariance, but they are not independent. In fact **cut_w(B)≡l(B) mod 2** for every physical mask because H and F(B) are odd. Equivalently l_i≡d_i mod 2 for every vertex; the singleton tests imply the full parity law. The transitive four-vertex core already separates uncorrelated from independent: among the six balanced masks the centers (H+cut_w) and charges are (6,±5), (6,±3), (5,0), (5,0). Its apex outdegrees are all the same, yet a center at 5 forces the gap zero. The six readings can be checked by subset-path dynamic programming in the preceding note.

This is another exact constraint on the selector: the balanced cut and gap have orthogonal first responses, but their possible values occupy a shared parity lattice, not a Cartesian product. The second moment is a compact additional metagraph row statistic, not a substitute for target coverage.

# Closed distance cycles recover the weighted covariance spectrum

Extend [Gauss's three-way distance identity](https://github.com/eliottcassidy2000/math/blob/a5a2b06929842cd2419a0441f57652275693e372/research/gauss-elliptic-level11-interval-corner-isometry.md). Let X_1,…,X_l be independent optimal signed words on the same weighted board, with mean-zero coordinates (global reversal suffices). Put W=Σ w_i and M_ij=√(w_iw_j) E[X_i X_j]. For l≥3, the closed cycle statistic is exactly

    E ∏_(a=1)^l [D(X_a,X_(a+1))−W/2] = (−1/2)^l tr(M^l),

where X_(l+1)=X_1. Each word appears in exactly two adjacent comparisons, so independence contracts its factors to the corresponding covariance entry; summing is the trace. At l=2 the same algebra gives the single-distance variance tr(M²)/4.

In fact if each word's full distribution is invariant under reversal, every product of centered comparisons whose graph has a vertex of odd degree vanishes, by flipping that one word. In particular all nonempty forest products vanish. The first nonzero mixed product needs a closed loop. For a simple closed cycle its sign is fixed by parity because M is positive semidefinite and has nonzero trace.

The known total weight is tr(M). Together with closed cycles up to the number of coordinates, using variance at order two, Newton identities recover the eigenvalue multiset of M. The marked interval and corner codes still cannot be distinguished this way: their [signed coordinate isometry](https://github.com/eliottcassidy2000/math/blob/a5a2b06929842cd2419a0441f57652275693e372/research/gauss-elliptic-level11-interval-corner-isometry.md) conjugates M. In contrast two loops sharing one word see a higher moment: if both loops have length l and otherwise use disjoint words, their joint centered product is

    2^(−2l) E[(Y^t M^(l−1)Y)^2],    Y_i=√w_i X_i.

Condition on the common word and contract the other words along each loop to get this exact expression. Subtracting the product of the two separate cycle values gives 2^(−2l) Var(Y^t M^(l−1)Y), nonnegative. Thus closing a first loop reads the covariance spectrum, while gluing two loops at a named common word can detect fourth-order information beyond it. This is a metric statement on the finite tournament code, not about rational rank.

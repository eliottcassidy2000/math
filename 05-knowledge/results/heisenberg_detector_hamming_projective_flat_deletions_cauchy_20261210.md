# Exact ternary detector ladder after deleting a projective flat

December 10, 2026. This evaluates [Kaczynski's generalized-weight reduction](https://github.com/eliottcassidy2000/math/commit/7bb131fc4b4b631085e5ff392723c6a6923c0da0) for a projective bank with an entire missing flat. The generalized-weight calculation works over any finite field; the detector consequence here is ternary and square-zero, not a Habiro result.

Let Λ have one nonzero column representative per projective direction in F_q^k except directions in a fixed h-dimensional linear subspace F, 0≤h<k. The output rank is k, the number of active axes is s=P_k−P_h, and P_t=(q^t−1)/(q−1). The case h=0 is the full projective parity-check bank (a Hamming-code kernel); h=k−1 gives an affine chart.

For a t-dimensional subspace V the number of surviving columns it contains is

    P_t − P_dim(V∩F) ≤ n_t := P_t − P_max(0,t+h−k).

This maximum is achieved simultaneously along a full flag: choose a basis for a complement of F first, then append a basis of F. Set C=ker Λ. For 1≤j≤s−k let t_j be the smallest t with n_t−t≥j. Then

    d_j(C)=j+t_j.

Indeed a support S of rank t has shortened-kernel dimension |S|−t, so supporting j dimensions requires j+t≤|S|≤n_t. Conversely on an extremal t_j-flat choose j+t_j surviving columns. They span t_j: if their rank were less, n_u for some u<t_j would then accommodate j+u or more columns, contradicting minimality. Their shortened kernel has exactly dimension j, attaining the bound.

All optimal sizes are achieved along one nested chain. Order the columns by first appearance along the extremal flag, and for each j take the first j+t_j columns. Its shortened kernel witnesses the optimum by the same argument. Thus nested quotients realize the entire rule, not just each cost separately.

Now specialize to q=3. If R central dimensions are retained, let j=s−R. For j≥1 the square-zero detector cost is

    k+s+j+t_j,

and for j=0 it is k+s. For example, with k=3 the full 13-direction bank begins with minimum supports 3,4,6,7,…,13. Delete a hyperplane and the remaining 9-direction bank has supports 3,5,6,7,8,9. Hence the cost ladders as the killed dimension increases are respectively

    full bank:    16,19,20,22,23,24,25,26,27,28,29,
    affine bank:  12,15,17,18,19,20,21.

The successive cost increases are one within a fixed rank plateau and two when the optimal support enters a new flat, apart from the first jump from zero killed dimensions.

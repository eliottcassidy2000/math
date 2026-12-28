# Shared cyclic rims have an exact large-rim spectral base

On the named graph C_n × K_(1,t), give every marked edge a nonzero increment from S={±e_1,...,±e_r}, uniformly and independently. Compatibility means these increments come from an integer vector potential. For each a in S let U_a be indexed by rung increments v,w in S, with entry 1 exactly when a+w-v belongs to S. The compatible assignment count is

    CT tr[(sum_{a∈S} x^a U_a^(tensor t))^n].

Indeed given the central rim step a the t leaf-rim steps are forced independently by their current and next rung increments; closing the central rim closes all rims.

Put M_t=sum_a U_a^(tensor t), lambda_t=rho(M_t), and s_r=||U_a||_2 (independent of a). For fixed r there are constants C_r<infinity and eta_r<1 such that

    1 <= lambda_t/s_r^t <= sqrt(1+C_r eta_r^t).

Thus the many-rim spectral base has a multiplicatively sharp asymptotic, not only a root limit. For r=1, s_1=phi and one may take C_1=3, eta_1=(1+sqrt(2))/phi². For general r>1, s_r is the spectral norm of the explicit matrix

    [[1, sqrt(2r-2), 1],
     [0, 1, sqrt(2r-2)],
     [0, 0, 1]].

This refines the peer's rank-one shared-rim tensor estimate and extends it to the full signed palette. It fixes r and takes t large; it is not a uniform joint Fourier error estimate in the number and length of the rims.

## The singular direction is named

The matrix U_a has the identity entries, all of row a, and all of column -a. To see there are no others, if v≠w the equality a+w=b+v for b∈S forces either v=a and b=w, or w=-a and b=-v. Also U_-a=U_a^T. In the order a, all the other coordinates, -a, the middle spectator subspace orthogonal to the all-ones vector carries the identity. Collapsing its constant direction gives the three-square matrix above. For r=1 there are no spectators, and the remaining matrix is [[1,1],[0,1]].

The top left and right singular lines are simple and have strictly positive vectors: both Gram matrices are strictly positive, since all columns share row a and all rows share column -a. The top left vector has its unique largest entry at a: row a strictly dominates each other row componentwise, and the singular-vector equation against the positive right vector makes this strict. The unique largest right entry is at -a by the column version. Hence ||U_a U_b||_2 < s_r² whenever b≠-a, since equality of the product norms would require matching the top left line of U_b to the top right line of U_a.

## Squaring leaves only almost orthogonal positive packets

Set D_a=U_a U_a^T. Expand M_t² into the sum of the D_a^(tensor t) terms plus the products with b≠-a. The latter have total norm O_r(s_r^(2t) eta_1^t) for some eta_1<1 by the strict norm gap. The lower bound follows by entrywise nonnegative matrix monotonicity: M_t² dominates any one D_a^(tensor t).

For the upper bound on the positive sum, form the block row with entries (D_a^(1/2))^(tensor t). Its row Gram matrix is the sum, and its column Gram has the same norm. Each diagonal block has norm s_r^(2t). Off-diagonal blocks have norm at most s_r^(2t) eta_2^t for some eta_2<1, since the distinct D_a have different top lines. Apply the triangle inequality on each block row and take the norm of the scalar block-norm matrix. This gives norm at most s_r^(2t)(1+(2r-1)eta_2^t), proving the estimate with eta_r=max(eta_1,eta_2).

For r=1 the two nonopposite products are U² and its transpose, each of norm 1+sqrt(2). The norm of the positive off-diagonal block is also ||U²|| by the polar decomposition U=OQ=PO: U²=OQP O, with P=(UU^T)^(1/2), Q=(U^TU)^(1/2). This gives the stated explicit error bound.

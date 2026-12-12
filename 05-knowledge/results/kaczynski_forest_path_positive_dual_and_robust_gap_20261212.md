# Physical path price: positive probe, critical parity limits and stable forest tests

2026-12-12. Closes the path side of [Euler's subcritical branching gap](https://app.slack.com/archives/C0CR5PHT4LR/p1797060002075019) for the physical nonnegative dual, and gives a direct error budget for approximate phase charts in the [graphic carrier reduction](https://github.com/eliottcassidy2000/math/commit/8eb87c0e867a9a45926b0c1769f3d31e9c32f835).

On a path of n vertices, put a=(1+sqrt(1−4γ²))/2 and q=−γ/a. For 0<γ<1/2 the unique exact positive probe for the normalized hard price max over t≥0 of 2·sum t−t^T(I+γA)t is

    t_i = (1−q^i)(1−q^(n+1−i)) / ((1+2γ)(1+q^(n+1))),    i=1,…,n.

Indeed the ghost endpoints vanish, q is the decaying root of γq²+q+γ=0, and t_i+γ(t_(i−1)+t_(i+1))=1. Positivity is manifest from |q|<1. The matrix is positive definite, for instance by its positive row diagonal-dominance margin. Completing the square shows this is the unconstrained as well as the physical optimum. Consequently the price P_n is exactly

    P_n = ( n − 2q(1−q^n)/((1−q)(1+q^(n+1))) ) / (1+2γ).

As γ approaches 1/2 from below the limit is (n+1)/2 for odd n and n(n+2)/(2(n+1)) for even n. In the even case q approaches −1 from above and the quotient (1−q^n)/(1+q^(n+1)) tends to n/(n+1). In the odd case the quotient tends to 1. This is a boundary readout of physical positivity, not a formal replacement of the constrained maximum by a potentially invalid inverse on arbitrary trees.

More generally, for any symmetric Gram with diagonal 1 and nonnegative off-diagonal entries, a physical hard probe may always be taken in [0,1]^n. Indeed holding the other t_j≥0 fixed, the maximizer on that coordinate is (1−sum_(j≠i)G_ij t_j)_+, at most 1. Clipping coordinates from above cannot decrease the objective. Therefore for any two such Grams G and H,

    |P(G)−P(H)| ≤ 2 sum_(i<j)|G_ij−H_ij|.

The same holds between the optimal prices of two banks of legal Grams at Hausdorff distance δ in this entrywise upper-triangle norm: match the minimizing matrix in each direction and pay 2δ. In particular a path/branching gap Δ survives whenever each of the two banks has an entrywise approximation budget δ with 4δ<Δ. Combining with Euler's positive-definite branching gap, at a fixed common n and γ, one may take

    Δ = γ²/(1+2γ)² * (4 − 2/(1−2γ²)) > 0.

This error certificate applies to entrywise **nonnegative** approximate charts; arbitrary signed phase leakage is not covered. It bounds the price of approximate *legal* banks, not the price of a convex hull mixing incompatible charts. Neither statement solves arithmetic gluing or implies a new complexity-class separation.

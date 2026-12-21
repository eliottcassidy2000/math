# A hidden-rank clock with binom(k+1,2)+k positive ties

The [paired cyclic clock](./erdos-positive-ties-quadratic-size-hidden-gram-clock.md) gives k(k+1)+1 ties. One does not need a second copy of the cycle. With k−1 silent rows and one sum test, **binom(k+1,2)+k** ties already give a hidden block whose only nonzero feasible rank is k, while all signed lifts pass. For k=7 the count is 35 rather than 57. This attains the dimension lower bound for the scalar-forcing range-equation construction, not a universal lower bound on all hidden-rank gadgets.

## Cycle and silent rows

Work over Q until the standard dyadic realization of the [optimal tie circuit](./shannon-space-reason-optimal-positive-tie-circuit-and-exposure.md). Put m=k(k+1)/2 and n=m+k−1. Use Erdős's cyclic list of m rational unit vectors u_i: e_a and (3e_a+4e_b)/5 for a<b. Their projectors span Sym_k. Let R,Y have n rows, as follows:

    for i=1,...,m:        r_i=u_i+u_(i+1),    y_i=u_i−u_(i+1);
    for a=1,...,k−1:      r_(m+a)=e_a,         y_(m+a)=0.

The latter are silent in Y. For any symmetric S, the sum of the first m numbers r_i^T S y_i is zero by telescoping. Also the cyclic row sum s=sum_{i=1}^m r_i has nonzero last coordinate (all displayed vectors are nonnegative and one is e_k). In particular the following implication holds:

    if (0,...,0) are the silent coordinates of Rv,
    and the sum of the cyclic coordinates of Rv is zero, then v=0.

As before R has full column rank: Rv=0 would force equality of all (u_i^T v)^2, then vv^T scalar and v=0. Write G=R^TR, T=R^TY, L=im R. The telescoping identity makes T skew. Then

    J=Y G^(-1) R^T − R G^(-1) Y^T − R G^(-1) T G^(-1) R^T,
    B=−P_(L-perp)+J

has skew J and JR=Y. Use z_i=e_i, z_0=−1 and compare h+B e_i+z_i with h+B e_i−z_i, using h±z_0 for the closing comparison. The intended line picture kills every z_i and B e_i, and the common displacement h is nonzero. Clear rational denominators once and shrink by a dyadic factor around a full-support dyadic subject to realize the comparisons as nonnegative dyadic lists on n+2 geometric labels. The three lists in each tie are distinct and have full support, so distinct representatives are available, exactly as for the paired clock.

## Only the full hidden rank survives

The exposing equation forces any PSD hidden block A to be supported on L, hence A=R S R^T for PSD S. The cross column x=−diag(AB) has, up to common sign, entries r_i^T S y_i. Its silent entries and its cyclic sum are zero. Feasibility requires x∈im A⊆L. The implication above gives x=0. Therefore every cyclic difference of the values u_i^T S u_i vanishes. Since the projectors span Sym_k, S is scalar. Conversely any nonnegative scalar multiple of I works with x=0. The nonzero feasible blocks have exactly rank k.

For this construction type the count is best possible. On a k-dimensional exposed space of hidden blocks, the homogeneous range equation on positive definite S is x(S) mod L=0, a linear map from the m-dimensional Sym_k to an (n−k)-dimensional quotient. If these linear equations already cut the space down to the scalar ray's span, their rank is m−1. Thus n≥m+k−1 and the circuit needs n+1≥m+k ties. This does not rule out fewer ties when extra linear solutions are present but their singular boundary blocks subsequently fail the stricter range test.

## Every signed lift still passes

Apply the [principal and bordered principal test](./erdos-positive-tie-corank-one-circuit-test.md). A principal kernel, extended by zero to w, would have w^TBw=0 and therefore w=Rv. On its active rows (Yv)_i would vanish. For each cyclic row either r_i^Tv=0 or y_i^Tv=0; this equates all the cyclic squared values, so v=0.

A bordered principal kernel similarly has w=Rv with coordinate sum zero, and Yv is constant on the selected rows. If one of the first k−1 coordinates of v is nonzero, its corresponding silent row is active and makes that constant zero, reducing to the principal case. Otherwise v lies on e_k and the sum of w is s^T v, which forces v=0 because s_k≠0. If w=0 the remaining bordered unknown is zero as well. Thus every signed lift passes. The improvement is general and does not assert a Moore realization at depth six.

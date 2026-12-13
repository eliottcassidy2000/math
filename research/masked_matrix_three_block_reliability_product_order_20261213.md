# Product orders the entire equal-cut three-block reliability curve

Combine the [precision curve](https://github.com/eliottcassidy2000/math/commit/4ca652baf331578b8feb9e7a3e6621c4c1bafaa2) with the [width-product order](masked_matrix_three_block_entropy_product_order_20261213.md). For three positive symmetric block widths with common sum and square sum, the triple with larger product has the strictly smaller attainable two-error spectral rate at **every** common Frobenius error exponent, not just at zero or at the exact endpoint. This is a consequence of the stated preprint-based local curve.

Let S=sum x_i^2, p_i=x_i^2/S, M=jS, and take the unit equilateral placement with half-perimeter Delta=3/2. For error exponent e>=0, the spectral rate above log_2 M is

    sup_{D_2(u||p)<=2e} { sum_i u_i log_2 p_i + Delta*H_2(u) }.

For e>0, convex duality (the strictly feasible u=p suffices) changes this to

    inf_{t>=0} { (Delta+t) log_2 sum_i p_i^((1+t)/(Delta+t)) + 2te }.

The maximization for fixed t is the ordinary Gibbs log-sum formula. A finite minimizer exists: as t tends to infinity the log-sum term stays bounded while 2te grows.

Write alpha=(1+t)/(Delta+t), so 2/3<=alpha<1. With the first two width moments held fixed, the derivative of sum x_i^(2alpha) with respect to the product is the second divided difference of the first derivative of x^(2alpha), as in the earlier note. It is strictly negative because 1<2alpha<2, so the third derivative is negative on the positive axis. This argument includes repeated endpoints by continuity. Therefore every finite-t dual objective strictly decreases as the width product grows. Evaluate at a minimizing t for the smaller-product triple to conclude the same strict ordering for the optimized rates. At e=0 the earlier direct Shannon derivative gives the strict ordering.

More generally the same argument works for any Delta in (1,2] since then 1<2alpha<2 for finite t>0. At Delta=2 and t=0 this strictness argument instead needs separate handling: sum_i p_i^(1/2) is already fixed by the common width sum, so the exact rates tie there. The unit equilateral result avoids this boundary.

For the two 33-cell twins, 16<20 fixes the sign at every precision, even though their exponents for reaching the respective exact rates differ. No numerical fitting or assumption about the shapes of their interpolating curves is necessary.

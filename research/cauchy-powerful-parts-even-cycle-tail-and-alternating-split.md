# Powerful-part even cycles: one logarithm and a uniform alternating split

This is the even counterpart of [Hardy's odd-cycle law](https://github.com/eliottcassidy2000/math/blob/9f0485c68d09537df88898f56b7b6493c0ced895/research/hardy-powerful-parts-odd-cycle-joint-tail.md). Take m=2r≥4 distinct fixed offsets a_i and let X_i be the sitewise powerful part at n+a_i. In natural density, for T→∞,

    dens{ X_i X_(i+1)≥T for every edge }
      ~ [binom(2r−2,r−1)/2] H(1/2,...,1/2) T^(−m/4) log T,

where H is the same joint square-removal Euler factor as in the odd cycle. In particular the square has rate T^(−1) log T and coefficient H. This fills in the Euler-factor constant beyond the [fractional-cover power exponent](https://github.com/eliottcassidy2000/math/blob/a3d6ad3918810c7ada2c5713e29a56d5316459a2/research/erdos367-935-powerful-pattern-fractional-cover-exponent.md).

Conditioned on the simultaneous exceedance, the vertex log shares (log X_i/log T) converge to (U,1−U,U,1−U,...), with U uniform on [0,1]. Independently, the odd and even *edge* log overshoot vectors split a common random total: the common sum has Gamma(shape 2r−1, scale 2) law, and given the total the two normalized r-vectors are independent uniform simplex points. The odd cycle instead has independent exponential edge overshoots and no alternating vertex freedom.

## Square-carrier integral

Use the fixed-offset signed coefficient expansion from the odd-cycle note: for a correction vector u of positive integers one sums over X_i=u_i b_i² with carrier weight ∏b_i^−2, and Σ_u |h(u)|∏√u_i<∞. Write K=(log T)/2 and y_i=log(b_i√u_i)−K/2 in the corresponding integral. Edge excesses in these coordinates are w_i=y_i+y_(i+1)≥0. Coordinates (z,w_1,...,w_(m−1)) with z=y_1 have Jacobian one. The final excess is w_m=w_1−w_2+⋯+w_(m−1). For A=sum of odd w and B=sum of the first r−1 even w, the constraint is 0≤B≤A; the final even excess is A−B. The density apart from the factor T^(−m/4)∏√u_i is exp(−A) dz dw.

The vertex lower bounds y_i≥log√u_i−K/2 constrain z to an interval. At fixed w,u, its endpoints are −K/2+O_(u,w)(1), K/2+O_(u,w)(1). Uniformly in u≥1 its length is at most K+2Σw_i, because each y_i differs from ±z by a signed partial sum of the w's. Dominated convergence shows that the z integral contributes K at leading order. The remaining integral is

    ∫_0^∞ exp(−A) [A^(r−1)/(r−1)!]^2 dA = binom(2r−2,r−1).

The two powers of A are the slice for the r odd edges and the simplex of the r−1 free even edges. They give the Gamma law for A and the two independent normalized splits. An edge log overshoot in the original units is 2w_i. The variable (z+K/2)/K tends independently to Uniform[0,1], and algebraically yields the alternating vertex shares.

## Discrete sum and uniform domination

For clarity, replacing the carrier lattice by the integral cannot simply use a compact region in the vertex coordinates, because its leading mass extends the full alternating direction. In each b_i use the box [b_i,b_i+1) in the continuous coordinate. Monotonicity retains every passing inequality, and b_i^−2 / ∫_[b_i,b_i+1) v^−2 dv = 1+1/b_i. This bounds the entire normalized carrier sum by a constant depending only on m times ∏√u_i, using the interval-length bound above. Boxes with some b_i<R for fixed R have z confined to an interval of bounded length in that coordinate, for each w; they contribute o(T^(−m/4) log T) at each fixed u.

On the remaining boxes, the product of the ratios is between 1 and (1+1/R)^m. For a lower squeeze require continuous edge products to be at least (1+1/R)^4 T and all continuous b-coordinates at least R+1. Taking floors then satisfies the integer inequalities. The constant for this modified threshold tends to the original as R→∞. This also works with fixed edge overshoot cuts and a fixed interval for the alternating share: on these boxes moving from continuous coordinates to floors changes edge log overshoots by at most 4log(1+1/R) and changes the scaled vertex log share by O(1/log T). Thus the conditional limits pass to the discrete lattice, then through the absolutely summable signed correction. Boundaries of these continuous limiting events have zero measure, so the squeeze identifies the claimed joint law.

This is a fixed-offset natural-density result, not a bound on the maxima of actual windows or a proof of Erdős #367/#935.

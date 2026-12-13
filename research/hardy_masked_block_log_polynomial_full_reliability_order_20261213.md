# A positive width-polynomial comparison orders the whole reliability curve

This extends [Littlewood's log-polynomial Shannon comparison](https://github.com/eliottcassidy2000/math/commit/6c812dae480ebdc1a4e36e88fb9a17d3e583ba57) and [Hadamard's three-block reliability result](https://github.com/eliottcassidy2000/math/commit/48f40c4117ce82fcc3dc4c5be3d77b7944861232). We use the [marked symmetric-block reliability formula](https://github.com/eliottcassidy2000/math/blob/4ca652baf331578b8feb9e7a3e6621c4c1bafaa2/research/marked_block_matrix_two_error_reliability_curve_20261213.md) in its own two-error model. This gives a sufficient comparison for arbitrarily many blocks, not a general no-crossing theorem.

Take positive width lists x,y of the same length with equal sum and square sum S. Set Q_x(t)=∏(t+x_i), similarly Q_y, and L(t)=log(Q_x(t)/Q_y(t)). For every noninteger s in (0,3),
 
    Σ x_i^s − Σ y_i^s = (s sin(πs)/π) · ∫_0^∞ t^(s−1) L(t) dt.

In particular, Q_x≥Q_y on [0,∞), not identically, forces a **strictly smaller** power sum for x at every exponent in (1,2), and a strictly larger power sum on (0,1) and (2,3).

Proof: put m=ceil(s). Substituting t=xu in the elementary beta integral gives x^s = c∫t^(s−m)x^m/(x+t) dt, where c=sin(π(s−m+1))/π. Long division leaves remainder (−t)^m/(x+t); the polynomial terms cancel by equal width moments of degrees 0 through m−1. The remaining integral is c(−1)^m ∫t^s L'(t) dt. Integration by parts gives the identity: the boundary term vanishes at zero since the widths are positive, and at infinity since L(t)=O(t^−3). This step compares each dual objective, rather than comparing only the optimizing tilts.

## Consequence for the actual model curve

For the unit equilateral model write Δ=3/2, p_i=x_i²/S, and let ε>0 be the error exponent. In the curve above the common baseline log₂(jS), the dual objective is
 
    (Δ+u) log₂(Σ p_i^((1+u)/(Δ+u))) + 2uε,        u≥0.

All its width exponents 2(1+u)/(Δ+u) lie in (1,2) for finite u. Hence each finite dual objective for x is strictly smaller than the corresponding one for y. Evaluate at a finite minimizing u for y to conclude strict ordering after optimization; the linear 2uε term guarantees a finite minimizer. At ε=0, Littlewood's Shannon integral gives the same strict ordering (equivalently differentiate the identity from the left at s=2). The argument applies to the same dual model whenever 1<Δ<2. It does not imply strictness at the exact endpoint of Δ=2, where equality of width sums can force a tie.

## Five-block exact example

For Littlewood's x=(2,2,9,9,14), y=(1,4,6,12,13), the common sum is 36 and the square sum is 366. Expanding gives
 
    Q_x(t)−Q_y(t) = 4 t²−36 t+792 = (2t−9)²+711.

Thus this pair has **no reliability crossing**, not merely an ordered Shannon endpoint, despite the negative linear coefficient. In contrast, equal cut ranks alone do not impose the polynomial inequality. No uniform complex approximation certificate or absolute shtuka is furnished by this comparison.

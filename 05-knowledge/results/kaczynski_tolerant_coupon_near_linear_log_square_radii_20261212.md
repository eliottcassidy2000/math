# Divisor coupon law at nearly linear tolerance

2026-12-12. The [fixed polynomial tolerance proof](https://github.com/eliottcassidy2000/math/commit/4b2ba433e6ef4042105e706abe84e7a94f947c18) and [Euler's parallel near-shift count](https://app.slack.com/archives/C0CR5PHT4LR/p1797058082560589) can be made uniform with a growing falling-moment cutoff. The complete short-divisor correction holds for

    s=m/r,   s log s ≥ C (log m)^2,

where C is a sufficiently large absolute constant, r≥1. In particular one may take r up to a sufficiently small constant times m log log m/(log m)^2. There are two new ingredients: use growing-order neighborhood concentration with controlled constants, and replace exact disjointness of short-period balls by a quantitative coupling. All bank-time centerings still divide by V_r; the formula holds for fixed-size and Poissonized draws.

## 1. Uniform ball-overlap estimates

For radius-r Hamming balls the overlap ratio is O(1/s) for any distinct centers by the outer-shell argument. More precisely, if center distance j≥6J, the ratio is at most 2(6/s)^J for every integer J≥1 once s is large. Indeed the event of lying ≥J shells below the outer sphere costs at most (2/s)^J by consecutive binomial volume ratios. Otherwise to be in the second ball the point must flip at least j/3 disagreement positions. Conditional on its weight at most r, the J-th hypergeometric binomial moment is at most binom(j,J)s^(−J). Since j≥6J, division by binom(ceil(j/3),J) costs at most 6^J uniformly, not a constant that grows factorially in J.

Choose J=max(2,ceil(3 log m / log(s/6))). The aggregate far overlap of any orbit, per ball, is then O(m^(−2)). Let b count shifts of distance <6J, including identity. The orbit volume fraction is at least 1/(2+C_1 b/s), with absolute C_1, by Cauchy–Schwarz. For b bounded, the sharper second union bound shows fraction 1−o(1).

## 2. The exceptional orbit census still pays

If b is above a large fixed B, projecting these shifts modulo the half-period d gives distinct circular fractions (antipodal words cannot both be very close). Two fractions have distance at most 1/b, so their difference shift has gcd at most d/b and distance <12J. The census is at most 2^(d/b) m^O(J), by one bit per cycle and specifying errors; sum also over b and d. There must be d≥m/(6J), since primitive differences repeat m/d times. The miss exponent is at least c d/(2+C_1 b/s). For B and s sufficiently large this beats (log 2)d/b by a fixed fraction of the miss exponent. That margin is Ω(min(m/J,s)). It beats O(J log m), with room to spare if the constant in s log s≥C(log m)^2 is chosen large enough. These exceptions do not affect even a vanishing short-period coverage factor: the remaining margin is at least a large multiple of log m.

If b≤B, volume is (1−o(1)) of full. Discard every such orbit with any shift at physical distance ≤4r: its primitive length d is at least s/4 and its near-shift census is 2^(d/3) exp(O((d/s)log s+log m)), by choosing the at most 4d/s primitive errors and accounting for signed cycle monodromy. This is 2^(d/3+o(d)) because s≫log m, and the miss probability is 2^(−(1−o(1))d). Thus every remaining intermediate or full orbit is good, with exactly disjoint internal balls.

## 3. Near-disjointness coupling for the short bank

Use a fixed cutoff R=m^(5/12). For two distinct short words from periods d,e≤R, their center distance is at least m/max(d,e)≥m/R. This is the same common-twist rectangular-grid argument from the fixed-radius proof. It no longer implies exact disjointness at these radii. But use the uniform overlap estimate in §1 with J_short=floor(m/(7R)). For each distinct pair their intersection fraction is at most exp(−Ω((m/R)log s)). The total number of short lifts is O(2^R), so the total Poisson mass of all their pair intersections is at most

    exp(O(R)−Ω((m/R)log s)),

which is exponentially tiny. In particular one may delete common sites and then replace the deleted mass for each class by independent Poisson filler, with at most that error in probability (sum over pairs bounds the total deleted intensity with multiplicity). The short bank thus has the same coverage probability as if its original orbit neighborhoods were disjoint, up to error negligible even relative to the divisor factor. The count of full good orbits touching short balls is still exp(o(m)), since there are only O(2^R) short centers and V_(2r)=exp(o(m)); their total miss probability is exponentially small, preserving exact independence of the retained full bank from the short sites under Poissonization.

For the good intermediate periods d>R, the original reciprocal-divisor tail applies since their volumes are exactly 2d V_r. Bulk factorial moments are unchanged: the overlap of two good full neighborhoods is O(1/s) fraction (each ball meets at most one other ball), giving exp(O_t(r)) in a fixed joint-miss bound, whereas the number of close tuples loses an exponential factor in m. The short divisor product is m^(−o(1)), so all preceding absolute errors are negligible relatively. The fixed-size squeeze uses V_r=exp(o(m)) as before. The same replacement of short-ball intersections transfers the coarse hard-edge powers and the primorial Dickman boundary layer after division by V_r.

The restriction is now in the low-gcd census rather than short-period geometric separation. This is a sufficient nearly linear tolerance, not a sharp threshold.

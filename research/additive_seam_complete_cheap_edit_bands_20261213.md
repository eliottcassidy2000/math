# Complete interaction bands at the pure cheap-edit slopes

Use the [fixed linear window theorem](https://github.com/eliottcassidy2000/math/blob/93590183c9cd414040cc2cf0dc54634d43cc47b0/research/additive_seam_fixed_linear_window_finite_edit_theorem_20261213.md). Fix k≥1 and take q=2^n sufficiently large depending on k. The entire cluster of attainable costs within a bounded distance of M₀+3kq/8 is exactly
[
M_0+rac{3kq}{8}+2t,qquad -T_8(k)le tle {kchoose 2},quad tinmathbb Z,
]
where T₈(k) is the number of cross-part pairs for k sites split as evenly as possible across 8 parts. In particular the low end is controlled by the eight optimal fibers, while the high end has no eight-color restriction.

## Bounds

For a board with a cheap edit count a and annihilator edit count b, its linear coefficient in units q/8 is 3a+4b. In a fixed linear window the edit count is bounded, so distinct linear coefficients are separated by order q even after including all pair interactions. A board near the displayed center therefore has 3a+4b=3k and at most k edited sites. Negative interactions only arise for pairs of edited addresses in different original fibers. Their count is at most T₈(k): balancing the eight sizes maximizes the number of cross-part pairs, and the maximum is nondecreasing in k. Positive interactions are bounded by binom(k,2). This bounds the entire cluster, including boards whose linear coefficient arises from a mixed edit count.

## Realizing every integer

Use k cheap edits. Choose the quotient phases arbitrarily and make the kernel coordinates of the edited sites affinely independent, by reserving k−1 coordinates of the kernel. For each edited site, the k−1 differences of kernel coordinates to the other sites form a linearly independent set. Each edit covector therefore assigns arbitrary binary values to these differences; extend these choices to the full covector by taking its quotient part zero and taking value one on a further independent kernel coordinate. The latter ensures it is cheap even if all prescribed pair values were zero. Thus every pair interaction can be turned on or off independently: put a one at both of its ends, or put zero at both.

For nonnegative t put all sites in one fiber and activate any t pairs. For negative t distribute sites across the eight fibers as evenly as possible and activate exactly −t cross-fiber pairs. The bounds are attained and every intermediate even offset occurs. Beyond k=8, the two endpoints are asymmetric: at k=9 there are 35 negative slots versus 36 positive slots. This is a direct eight-fiber packing effect, not a numerical feature of the small cases.

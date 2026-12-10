# Exact shortest positive packets for every pair of frequencies

December 10, 2026. This extends the [first/fourth harmonic optimum](https://github.com/eliottcassidy2000/math/commit/7502ed4bb76e7f3a581f2ad3a2bc6c1005ca2149) and the [near-1:2 safety result](https://github.com/eliottcassidy2000/math/commit/f357398e8076230385f8b4c2c5a11d67ba624892). For any positive frequencies γ and rγ, r>1, the shortest interval supporting a positive probability measure with both Fourier moments zero is described by **one scalar extremum and one monotone root**. The optimum is unique up to translation.

Normalize γ=1 and center the intervals. The width below is 2a in these units, and must be divided by γ for general frequencies.

* If 1<r<3, take a=2π/(r+1). There are three atoms at −a, 0, a. Their two equal endpoint weights are 1/[2(1−cos a)] and their center weight is −cos a/(1−cos a).
* If r is an odd integer, take a=π/2. The two endpoints each have weight 1/2.
* If r>3 is not an odd integer, there are four atoms ±s,±a, with 0<s<π/2<a. Put C=cos(rπ/2) and q(t)=cos(rt)/cos t. If C>0, let q_* be the minimum of q on [0,π/2); if C<0, take its maximum. The extremum occurs at a unique s. Let a be the first t>π/2 such that q(t)=q_*. It lies strictly before the first zero of cos(rt) after π/2. Give the outer pair total mass cos(s)/(cos(s)−cos(a)) and the inner pair the complementary mass, split equally within each pair.

The last recipe is a single-variable specification with no multidimensional search and includes the quartic case r=4. It also describes genuinely two-frequency optima with off-critical Mellin zeros, as shown below. The [two rational readings](https://github.com/eliottcassidy2000/math/commit/d96308ec5774ad453749fecc9f6d465682f6aa88) still retain the GRH converse in that case.

## Optimality and uniqueness

For 1<r<3, the dual certificate cos t−cos(rt)=2 sin((r+1)t/2) sin((r−1)t/2) is nonnegative on [−a,a], and vanishes precisely at 0 and ±a. At a, both cosines coincide and are negative. The three masses are then forced by mass and the first sine and cosine moments. No shorter interval works, since dropping both endpoints leaves only the atom at 0. For odd integer r, the first moment alone requires width at least π, and at equality forces equal endpoint masses; the second moment also vanishes.

For the remaining case, q(t) on [0,π/2) tends to infinity with sign C. The selected extremum has sign opposite C and lies strictly inside the interval: when C>0 the negative lobe centered at π/r is available; when C<0 we have r>5, so the positive lobe centered at 2π/r gives a value strictly above q(0)=1. Among lobes of the favorable sign, translating a point by 2π/r preserves the numerator and strictly increases the magnitude of the ratio on the positive half. Thus the extremum occurs in the last favorable lobe, which is complete because the sign at π/2 is unfavorable.

On that lobe the logarithmic derivative of |q| is −r tan(rt)+tan t. At any zero of this derivative its own derivative is 1−r²<0. Since |q| vanishes at the lobe's endpoints, its maximum is attained at exactly one such zero. On the right of π/2 up to the first zero of cos(rt), the ratio has the same sign as q_* and its magnitude goes from infinity to zero. The logarithmic derivative starts negative and cannot have a zero: any zero would be a strict crossing from positive to negative. Therefore the equation at a is uniquely solvable there and q'(a)≠0.

Now the dual certificate

    sign(C) [cos(rt)−q_* cos t]

is nonnegative throughout [−a,a] and its only zeros are ±s and ±a. Any measure killing both moments integrates it to zero. A shorter interval cannot retain ±a after centering, and the remaining support has positive first cosine. At a, the proposed masses give zero cosine moments by construction. For uniqueness beyond symmetric measures, the two sine equations are independent in the two pair-mass differences. Indeed q'(s)=0 gives sin(rs)=q_* sin(s)/r, whereas q'(a)≠0 says sin(ra)≠q_* sin(a)/r. The determinant of the sine system is consequently nonzero.

## Two frequencies can already produce off-line roots

Take r>3 sufficiently close to 3, and write δ=π(r−3)/2, u=π/2−s. Then s→π/2 as r decreases to 3: on each compact subinterval the ratio tends to q_3(t)=4cos² t−3, whose infimum −3 is approached only at π/2. This compact comparison also shows a→π/2: for any fixed t>π/2 sufficiently close to π/2, the ratio tends to q_3(t)>−3, while the inner extremum is at most q_r(t_0) for any fixed t_0<π/2 chosen sufficiently close to π/2.

Near 3 we have C>0 and cos(ru)>0. Directly,

    q(π−s)−q(s) = −2 sin δ cos(ru) / sin u < 0.

Here π−s lies before the first right-hand cosine zero for r sufficiently close to 3. Thus a>π−s by strict monotonicity on that interval. In particular cos s<−cos a, so the optimal **inner pair is heavier** than the outer pair. The ratio a/s is continuous for r>3 near 3 (the stationary point and crossing are simple), tends to 1 and is always >1; hence it takes irrational values. For such ratios the [two-cosine safety test](https://github.com/eliottcassidy2000/math/commit/f357398e8076230385f8b4c2c5a11d67ba624892) proves nonreal Fourier zeros of the optimal packet. The automatic safety of two-frequency optima near 1:2 therefore does not extend to all two-frequency pairs.

This is an unconditional positive-moment theorem; using it to shorten an actual Dirichlet prime window requires suitable certified ordinates and remains conditional on the forward GRH hypothesis.

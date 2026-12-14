# The two Hall covers have the same global existence test, but not the same marked fibers

Let C and D be the [ordered-root and oriented-discriminant quartics](https://github.com/eliottcassidy2000/math/blob/e49b5113c6a49d9400af2705a858a138fff489b8/research/hall_cubic_ordered_roots_three_isogeny_20261214.md). Over every characteristic-zero field K,
```
C(K) is nonempty  iff  D(K) is nonempty.
```
This concerns **some** rational point of each curve; it does not say that each particular D-point lifts to an ordered-root point. Moreover there are infinitely many imaginary quadratic fields with an actual nondegenerate ordered lift, in **each** of the two locally admissible quadratic lanes at 3.

## Degree two and degree three erase only the existential distinction

Both curves are smooth proper genus-one curves with a degree-two map to the parameter line (r for C, k for D). The cyclic ordered-root forgetful map C→D in the cited construction has degree three. The forward implication is immediate. If D has a rational point, its pullback is a K-rational effective divisor of degree three on C. The fiber over any K-rational point of the r-line gives a K-rational effective divisor of degree two on C. Their difference is a K-rational divisor of degree one. Riemann–Roch for genus one produces one nonzero section over K (the complementary divisor has degree −1), so its class has an effective K-rational representative of degree one, necessarily a K-point. This reverse step moves the point and need not preserve the D-fiber. Equivalently C and D have the same index, one or two.

## Actual simultaneous lifts in infinitely many fields in both lanes

Write C as w²=F(r)=−3r⁴−3r²−1. For an integer r, F(r)≡−1 mod 3. Its negative squarefree part d therefore satisfies d≡2 mod 3, the inert lane. For r=u/3 with u prime to 3, clear the fourth-power denominator:
```
81F(u/3)=−3(u⁴+9u²+27).
```
This integer has valuation one at 3 and unit ratio to 3 congruent to −1. Its negative squarefree part satisfies d≡6 mod 9, the good ramified lane. In both constructions the choice of d gives a point of C in Q(sqrt(d)), and the degree-three map then gives a D-point at the very same parameter. The finitely many degenerate r-values can be excluded.

To obtain infinitely many distinct fields in either lane, take any finite list of already used prime divisors and enlarge it by 2,3 and the primes of bad reduction of the relevant homogenized polynomial. For all the listed primes other than 3 choose the integer variable zero modulo that prime; the constant term is a unit there. For the ramified lane choose u≡1 mod 3, fixing the valuation at 3 to one; the inert lane always has valuation zero at 3. As the variable grows on this CRT progression the polynomial grows in absolute value, so a new prime outside the list divides some value. At this new prime the reduction is separable. Choose a lift of the root modulo that prime squared which has valuation exactly one, while preserving the old CRT conditions. The resulting quadratic field ramifies at a prime absent from all previous fields. Repeat. This produces infinitely many in each lane, without any conjecture on squarefree polynomial values or primes produced by a polynomial.

The [density classification](https://github.com/eliottcassidy2000/math/blob/153c1b94558cb64625b8d2d32c6ede7f1550e886/research/hall_norm_conic_imaginary_quadratic_false_lift_density_20261214.md) is a different assertion: it counts local solubility, not these actual global points. No positive density of global lifts, or preservation of a prescribed D-point, is claimed here.

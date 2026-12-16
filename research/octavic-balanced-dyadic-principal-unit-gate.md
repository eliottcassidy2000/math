# A principal-unit gate beyond the dyadic octavic valuation gate

2026-12-16. Strengthens [the balanced dyadic gate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/aaf9db02c65c8ab4f07db00037eec3435a45bfdd/sources/octavic-dyadic-common-exponent-exact-ramification-gate-20261216.md) under additional marked coefficient hypotheses. We use the same released [common-exponent comparison](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-12/src/P/M02276.lean#L294-L305), taking the integral data of the coefficient ratios as part of the input. Unit coefficients alone do not imply the congruence conditions below.

Let v be the normalized integer valuation of a finite extension K/Q2, e=v(2). Suppose the four-vector [X²:X⁻²:−2Y²/W²:−2Y⁻²/W²] is projectively represented by c_i u_i^N in K, and the coefficients are units at this place. Put s=v_2(N). The two reciprocal-pair ratios imply
```
X^4 / r_X = (u_0/u_1)^N,   Y^4 / r_Y = (u_2/u_3)^N,
r_X=c_0/c_1,               r_Y=c_2/c_3.
```
If e<N the previous gate gives v(W)=e/2 and 4|e. The two return equations give X+X⁻¹=2/W−2 and Y+Y⁻¹=W−2. Thus
```
v(X−1)=v(Y−1)=e/4,  v(X^4−1)=v(Y^4−1)=e.
```
Indeed (X−1)²/X=2/W−4 has valuation e/2, and similarly for Y. Expand the fourth powers: in each expansion only the pure fourth power of the increment has valuation e, since 4,6,4 have valuations 2e,e,2e. Write bar for reduction. The same calculation reads the leading units explicitly:
```
overline((X^4−1)/2)=overline(2/W²)=lambda,
overline((Y^4−1)/2)=lambda^(-1).
```
For example the leading term in the X expansion modulo valuation >e is (X−1)^4, and (X−1)^4=X²(2/W−4)². Both increments are computed in the same chart.

A unit with residue 1 that is an Nth power can be written as the Nth power of a principal unit: remove the Teichmüller part of its root, which has Nth power 1. If such an Nth power differs from 1 at valuation exactly e, then 2^s divides e. In fact, after the odd factor of N, each squaring strictly doubles the valuation below e, by (1+z)^2−1=z(2+z). At or above e the next valuation is at least 2e, so hitting e exactly requires s uncancelled doublings.

Consequently, when e<N and 2^s does not divide e, if v(r_X−1),v(r_Y−1)>=e they must satisfy both exact first-unit-digit tests
```
r_X = 1 + 2 lambda   (mod valuation >e),
r_Y = 1 + 2 lambda^-1 (mod valuation >e).
```
Here field representatives for residue elements are arbitrary in the indicated congruence. To justify the full tests, if v(r−1)<e then v(X^4/r−1)=v(r−1) can occur for an Nth power only if 2^s divides v(r−1), by the same repeated doubling. Thus the displayed equality is required **when v(r_X−1),v(r_Y−1)>=e**; it is not asserted if one coefficient ratio has a shallower unit digit.

In particular, if either r_X or r_Y is congruent to 1 modulo valuation >e (e.g. is rational and congruent to 1 mod 4), then e is divisible by 2^s in the e<N regime. The contribution of all such named dyadic places outside coefficient support can be charged with denominator max(4,2^s) in the degree-weighted radical estimate: for e>=N the same numerical lower bound already holds when N>=7. Other places still use the previous denominator four. If both ratios are rational units, e<N and 2^s does not divide e, the displayed tests force both ratios to be 3 mod 4 and lambda=1. This last condition is equivalent to v(W+2/W)>e/2. Thus on the balanced boundary v(beta)=e/2, arbitrary rational unit ratios do not rescue the small ramification case.

## The earlier sharp example fails the sixteenth-power test

Take the same explicit balanced chart W=√2, X=Y, X+X⁻¹=W−2, in the e=4 field from the earlier note. Since v(X−1)=1 and v(W)=2,
```
X^4+5 = 4[(1−W)X²+1] = 4[W(1+3X)−4X]
```
has valuation exactly 11. The inner terms have valuations 3 and 8. For any rational 2-adic unit r, v(r+5) is a multiple of 4 or infinite. Therefore v(X^4/r−1) is either 4, 8 or 11, and the maximum 11 is attained whenever r≡−5 mod 8. But any principal sixteenth power differs from 1 by valuation at least 12: four successive squarings starting at valuation at least 1 give lower bounds 2,4,8,12. So if 16|N this particular chart cannot satisfy even its first reciprocal-pair power relation with rational unit coefficient ratio. Its four *valuations* still agree identically; the missing test was the leading unit read. This is neither a global impossibility statement nor an exclusion of arbitrary ramified coefficient ratios.

## Archive connections

- [Golden-quintic Frobenius phases](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/05-knowledge/results/golden_quintic_recursive_colors_20261203/HECKE-BRIDGE.md) separate a scalar summary from the same marked permutation. Here the shared valuation is a scalar summary; the two reciprocal-pair unit residues carry extra data.
- [Golden additive ray colors](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/05-knowledge/results/golden_colors_quintic_euler_20261203/PRIME_PHASE.md) strip the scalar residue before reading nilpotent unit coordinates. We likewise remove the Teichmüller factor before repeated squaring, but no logarithm is needed at this wild prime.
- [Frieze shear and a residual CRT bit](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/research/frieze-wedge-all-unit-shears-crt-order-obstruction.md) asks for an extra read only in a remaining alias fiber. Here one reads the principal-unit digit only after the valuation profile has entered the balanced fiber.

# Rootwise precision for the actual gluing test, not just its Smith type

Fix one chart P(T)=∏(T−a_i) in a DVR R, and write S=R[T]/P. The other chart has distinct roots b, all disjoint from the a_i. The obstruction compares the two polynomial remainders modulo the ideal QS in S, where Q=∏(T−b). Thus recovering *the ideal in the named left quotient* is stronger than recovering its abstract Smith group. This is complementary to the [minimal presentation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b042464380735f98ee4d1d05118c8d973e30f68e/notes/gcd-size-minimal-local-smith-presentation.md).

## An exact single-root movement threshold

Move one right root b to b+δ, keeping all cross valuations unchanged. The two ideals in S are equal **if and only if**
```
v(δ) ≥ v(P(b)) = ∑_i v(b−a_i).
```
Indeed Q is invertible over the fraction field in the reduced algebra S_K. Cancellation of every unchanged right factor leaves the ratio
```
Q'/Q = 1 − δ/(T−b)
     = 1 + δ·P_b(T)/P(b)   in S_K,
P_b(T) = [P(T)−P(b)]/(T−b).
```
The polynomial P_b is monic of degree deg(P)−1. The displayed polynomial is therefore integral as a remainder exactly at the stated threshold (also in degree zero for P_b, where adding 1 cannot remove a denominator). Under the fixed cross valuations, the determinant of multiplication by the ratio is a unit, so an integral ratio has an integral inverse. This is exactly equality of the two principal ideals in the named quotient; an abstract isomorphism of quotients is not enough.

For moves of all right roots, the respective summed cross valuations are a sufficient digit budget by multiplying the certified ratios. The individual tests need not be necessary for combined moves, because nonintegral ratios can cancel. The exact simultaneous criterion is that the degree <deg(P) interpolant of the named values Q'(a_i)/Q(a_i) be integral, under the same total determinant-valuation hypothesis. That interpolant is the common-coordinate change of generator. No right-right valuation is needed for the budget. On an equal-scale r-site left chart the uniform budget for the entire right chart is rk, matching the [Smith-precision comparison](https://github.com/eliottcassidy2000/math/blob/8de72036deb99a92ae388d9577bedf8f3193b9e5/research/littlewood-shtuka-sharp-linear-equal-scale-root-precision.md) in the equal-degree case, but here it controls the actual gluing ideal on a fixed left chart.

## One missing bit changes a gluing decision with the Smith type fixed

Over ℤ₂ take left addresses (0,4) and singleton right addresses 8 and 24. The boards agree through four address bits, and both cross valuation rows are (3,2). Both quotients are ℤ/32, so all Smith data agree. But the same fixed left report f(T)=T−8 with zero on the right glues at 8 and fails at 24. In the named quotient with the singleton b, the obstruction is precisely f(b) modulo P(b); those values are 0 and 16, and v(P(b))=5 in both cases. The linear monic coefficient of P_b certifies precisely which precision digit is missing. This is a finite transport result, not a construction of global descent.

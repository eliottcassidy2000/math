# Crossing barriers for four CRT reads and the raw score

The [mass-marked fourth read](https://github.com/eliottcassidy2000/math/blob/1789c71223c33b5bbaf98a46da3052ac370a8c92/research/euler-gilbreath-crt-mass-marked-fourth-read.md) cancels low powers of the suffix weights. Without truncating its series, the same four channels force a different, exact obstruction: two tails giving equal reads must have sufficiently interlaced counting staircases. With only mass and the first ratio fixed, **two crossings can already decide the raw score** under a rational prefix condition met by the common saturated block.

For two finite or summable suffixes A,B with atoms in (0,h], h<1/4, define
```
N_A(x)=# of A's weights >=x,     N_B(x)=# of B's weights >=x,
D(x)=N_A(x)−N_B(x).
```
A sign change is a switch between strictly positive and strictly negative parts, ignoring intervening zeros. Count as distinct only different multisets. Write m for total mass, T_j for product(1−jx), R=T_2/T_1 and H=T_4/T_1. This is threshold-count order, not the majorization comparison of cumulative sums at a named rank.

## 1. Exact minimum requirements on crossings

* Equal m,R requires at least two sign changes of D.
* Equal m,R,H requires at least three.
* Equal m,T_1,T_2,T_4 requires at least four.

For a differentiable channel g with g(0)=0, its difference is ∫g'(x)D(x)dx. This holds for the log channels as well as x: g' is bounded on [0,h] and ∫(|N_A|+|N_B|) is finite. Thus equal readings say that D is orthogonal to the corresponding differentiated channels.

For the four-read claim multiply the derivatives by J=(1−x)(1−2x)(1−4x). The mass derivative becomes J; the three log derivatives become nonzero multiples of the three quadratics obtained by omitting one factor of J. Those quadratics are independent by evaluation at the three distinct omitted roots. Hence the numerator span is every cubic or lower polynomial. A discrepancy with at most three signs switches can be multiplied by a polynomial with one root in each switch and the appropriate overall sign, producing a strictly positive integral against 1/J. This is impossible.

For m,R,H, the numerator span is J, 1−4x, 1−2x, because (log R)'=−1/((1−x)(1−2x)) and (log H)'=−3/((1−x)(1−4x)). The last two span all linears. J is strictly convex on [0,h], since J''=28−48x>0. For exactly two switches subtract the secant of J through the two switch points; it has sign +,−,+. For zero or one switch use a constant or linear polynomial. For just m,R multiply by V=(1−x)(1−2x), giving the test functions V and 1; strict monotonicity of V rules out zero or one switch.

A useful corollary: at one common fixed prefix, if two different zero-score suffixes have both ratios and mass equal, the zero-score equation also forces T_1 equal, hence their counting staircases must switch at least four times. Short-read equality is not implied by equality of completed masses.

## 2. A raw-score decision when exactly two switches remain

Take a common prefix with channel products A1,A2,A4, and let K=4A1−4A2 R for the same value of R on both suffixes. Assume h≤1/64 and K≥24 A4. If two suffixes have equal m and R and D has exactly two changes, the suffix whose D is positive at both ends has **larger** raw score. If D is negative at both ends, reverse the winner. Zeros at the ends themselves do not count.

Indeed write the score plus one as T_1(K+A4 H). Its logarithmic difference is
```
Delta log T_1 + eta Delta log H,       0<eta<=1/25,
```
by the mean-value theorem in log H, since H≤1 and K≥24A4. Multiply the derivative of this combined log channel by V=(1−x)(1−2x), and use z=V(x) as the coordinate. The two terms become
```
P(z) = −1+2x(z),
Q(z) = −3(1−2x(z))/(1−4x(z)).
```
Writing a=1−4x and b=3−4x, differentiation gives
```
P''=8/b^3,     Q''=−48/(a^3 b^2)−24/(a^2 b^3),
P''/(−Q'') = (1−4x)^3/(21−36x).
```
The last ratio decreases on [0,1/64] and its endpoint value is strictly greater than 1/25. Thus P+eta Q is strictly convex in z. Subtract the secant through the two switch points: the resulting function has sign +,−,+ in z, and the same outer signs in x because z is strictly decreasing. Subtraction does not change the integral against D/V, by the equal m and log R constraints. The sign of the logarithmic score difference follows, and exponentiation preserves it.

The prefix condition is automatic when its mass S is between 7/8 and 9/10 and all its weights are at most 1/64: A1≥exp(−64S/63)>0.40, A2≤exp(−2S)<0.18, A4≤exp(−4S)<0.031. These rational inequalities give K>0.88>24 A4 for every R≤1. For the full common saturated block from 389 through 1698349, a sieve and rational outward reciprocals at scale 10^16 give
```
number=127945;  8816817179567118 <= 10^16 S <= 8816817179695039.
```
This verifies the condition for that prefix using the block in the [bank envelope](https://github.com/eliottcassidy2000/math/blob/0e8d121d811ff6e8ab68f9d4147d558b2ad40105/research/gilbreath-carrier-crt-sharp-reciprocal-budget.md).

This criterion requires the two named suffix readings and a common prefix. It does not compare two different-prefix greedy completions just from their masses, decide all roster ties, or assert consecutive-prime attainment.

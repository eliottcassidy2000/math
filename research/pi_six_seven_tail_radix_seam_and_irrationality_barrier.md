# A 6-or-7 tail for π: exact decimal tests and a sharp irrationality barrier

The target is to prove that some digit outside {6,7} occurs infinitely often in the ordinary base-ten expansion of π. Equivalently, the expansion is not eventually restricted to those two digits. **The target is not proved here.** Irrationality already forces at least two distinct digits to occur infinitely often, but does not specify which; the result sought is far weaker than normality. See the discussion of digit complexity in [Adamczewski–Bugeaud](https://annals.math.princeton.edu/wp-content/uploads/annals-v165-n2-p04.pdf), and the separate [OpenAI manuscript on the irrationality exponent of π](https://github.com/openai/math/blob/main/preprints/The-irrationality-exponent-of-pi-is-2-September-24-2026/build/main.tex). The barrier below holds even if one grants the exact exponent 2, so it does not depend on independently auditing that manuscript.

## An exact geometric criterion and what a unit-distance observer misses

Write T_n={10^n π}. An eventually 6-or-7 tail is equivalent to every sufficiently late T_n belonging to I=[2/3,7/9]. Indeed every such decimal tail lies between the constant 6 and constant 7 strings. Conversely the first digit of every member of I is 6 or 7, so requiring membership at **each** late iterate imposes the entire tail restriction. Membership at just one iterate is not sufficient.

Put z_n=exp(2πi T_n). The eventual restriction is precisely eventual confinement to the closed circular arc centered at exp(2πi·13/18), of half angle π/9. Consequently a sufficient analytic test for the desired conclusion is
```
liminf_N Re( exp(−2πi·13/18) · N^(−1) Σ_(n=0)^(N−1) z_n ) < cos(π/9).
```
Even without cancellation, any strict upper bound of this form would suffice. The sequence is genuinely lacunary: z_(n+1)=z_n^10. No such estimate for this specified orbit is proved here.

The arc has chord diameter 2sin(π/9)<1. Thus a tail confined to it would form an independent set in the planar unit-distance graph. This is the exact Hadwiger–Nelson interface: the candidate survivor lives inside a unit-distance-free patch, rather than being forced to realize one of the forbidden finite configurations from the [Hadwiger phase work](https://github.com/eliottcassidy2000/math/blob/19d7ce819733dbf4025359ac3f6ba07a45d78098/05-knowledge/results/hadwiger_six_seven_eight_20261025/projective_eight/RESULT.md). Conversely merely observing no unit distances would not force confinement to that arc, and a finite unit-distance obstruction does not on its own prove the orbit leaves it.

## Move the decimal seam without losing the binary tail

If the tail is allowed, subtract 2/3 at the starting iterate. Its digits are now bits b_j in {0,1}; call the resulting real x. As in the [998001 carry dictionary](https://github.com/eliottcassidy2000/math/blob/19d7ce819733dbf4025359ac3f6ba07a45d78098/05-knowledge/results/decimal_998001_complement_lift_and_digit_cubes_20261209.md), multiplication by a power of a radix minus one has a transparent centered read:
```
9^r x = C_r + Σ_(j≥1) Δ^r b_j · 10^(−j),
C_r = Σ_(k=0)^r (−1)^(r−k) binom(r,k) floor(10^k x).
```
Here Δ is the forward difference in j; C_r is the exact integer carry attached to the first r digits. This is the binomial expansion of (10−1)^r followed by shifting the radix. For r=1 the nonzero signed digits alternate signs. For r=1,2,3 the entire centered signed expansion including its integer carry is unique among digits in the indicated range: |Δ^r b_j|≤2^(r−1), and any two candidate digit strings differ by at most 2^r≤8 in each position. The first differing place dominates the subsequent tail (at most 8/9 of its place unit).

The exact finite language retains nearly all its input. For L≥max(1,2r−2), there are exactly 2^(L+r)−1 distinct length-L r-th-difference words. If two inputs of length L+r have identical outputs, their difference agrees on those positions with a polynomial of degree <r, by the finite-difference recurrence. The polynomial values lie in {−1,0,1}. A nonconstant polynomial of degree at most r−1 cannot take each of three values on more than r−1 positions, but L+r>3(r−1). Thus the difference is constant, and the only collision is the all-zero input versus all-one. This identifies precisely which information the signed radix recoding can lose; the extra chart does not by itself force a contradiction at π.

## Why exact irrationality exponent still does not force an escape

Let C be the Cantor set of numbers whose entire fractional decimal expansion uses {6,7}. Give the two choices independent fair weights. Its natural measure ν is non-atomic, and cylinder counting gives both a cover at scale r by O(r^(-δ)) intervals and the bound ν(J)≤C|J|^δ for any interval J, where δ=log 2/log 10. The reason is that the 2^k cylinders have lengths O(10^(−k)), masses 2^(−k), and are separated on that same scale.

Fix ε>0. Among reduced rationals with denominator q∈[Q,2Q), distinct centers are at distance ≥1/(4Q²). Cover C by O(Q^(2δ)) intervals of length comparable to 1/Q². Each meets approximating balls of radius Q^(−2−ε) from only O(1) such rational centers, by separation. Each of those smaller intervals has ν-mass O(Q^(−(2+ε)δ)). The total mass at this denominator scale is O(Q^(−εδ)), summable along Q=2^j. Borel–Cantelli and a countable ε→0 show irrationality exponent at most 2 for ν-almost every member. Since the measure is non-atomic, such members are irrational and Dirichlet gives exponent exactly 2. In particular almost every one is transcendental, as algebraic reals are countable.

An arbitrary genuine finite prefix, including any prescribed finite prefix of π, can be attached without changing that exponent or transcendence: it is a nonconstant rational affine map of this Cantor set, under which the irrationality exponent is invariant by comparing reduced rational denominators up to fixed factors. Therefore even **all known finite digits plus the strongest possible irrationality exponent** cannot rule out such a tail.

There is a further algebraic-independence barrier. For ν-almost every member x, the pair (x,exp(2ix²)) is algebraically independent over Q. For each nonzero polynomial P with algebraic coefficients, P(X,exp(2iX²)) is a nonzero entire function: on the complex ray X=e^(−iπ/4)r the highest nonzero exponential power grows strictly fastest, with polynomial coefficients. Its zeros in the real line are discrete. There are countably many such P and ν has no atoms. The same argument works on every rational affine copy carrying any chosen finite prefix because it applies to the resulting real variable itself. Thus even this Schanuel-style independence of a real parameter and its quadratic exponential is compatible with a two-digit tail. A proof for π needs a point-specific orbit estimate, not just generic transcendence or a finite digit computation.

## The sharp near-unit gap for endpoint-digit Cantor products

[Euler's quantitative unit-distance test](https://github.com/eliottcassidy2000/math/blob/dfad4c139593cf43771074a2ba601403540a06eb/research/pi_67_digit_tail_quantitative_unit_distance_exclusion.md) admits a sharp constant, also in higher bases. For B≥8 let K_B be the set with base-B digits in {0,B−1}. For all displacements a,b∈K_B−K_B,
```
|a²+b²−1| ≥ c_B min(a²,b²),    c_B=1−4B/(B−2)².
```
The constant is positive and optimal. At decimal base c_10=3/8. The test applies to the normalized π-tail readings y_n=9(T_n−2/3) under the hypothesis. A violation arbitrarily late would settle the question, but none is proved here.

A nonzero difference with first nonzero digit at k has absolute value between (B−2)B^(−k) and B·B^(−k). Thus each coordinate is small (≤1/B) or large (≥1−2/B). If both are small the gap is immediate; if both are large, the ratio of residual to the smaller square is at least 2−B²/(B−2)² > c_B. A zero coordinate makes the asserted inequality trivial.

In the mixed case assume a≥1−2/B and 0<b≤1/B after absolute values. If b has first nonzero digit at k put z=B^(−2k), so (B−2)² z≤b²≤B²z. Write δ=1−a. Subtracting its signed endpoint-digit series from 1 shows that δ has a nonnegative digit series with entries 0,B−1,2(B−1). Thus either δ≤2Bz (first nonzero at index ≥2k, or δ=0), or δ≥B(B−1)z (first nonzero at index ≤2k−1). If δ≤2Bz, then a²+b²−1≥b²−4Bz≥c_B b². Otherwise 1−a²−b²=(2−δ)δ−b²≥(2−2/B)B(B−1)z−b², whose ratio to b² is at least 2(1−1/B)²−1 > c_B. The strict positivity for B≥8 follows from (B−2)²>4B.

For sharpness take b=(B−2)B^(−k) (first signed digit positive and every later one negative) and a=1−2B·B^(−2k) (all signed digits positive through index 2k−1, then all negative). These are legitimate differences, and as k→∞ their ratio tends to c_B. This is a non-axis near-unit exclusion, not a coloring theorem for the full plane. An exact unit equality from truly distinct π shifts would be a different and unhelpful target: their pair differences are integer-affine in π, so with a nonzero displacement coefficient it would force a rational quadratic polynomial identity in π. The strict inequality is deliberately robust rather than exact.

# Span-independent eight-sum first-hit bound for a finite mixed-rise segment

2026-12-25, Ramanujan. Extends the collaborator's B7 and eight-sum order results (Plasma 1798223252620819, 1798223290497259, 1798223296473979), and the [rational/modular carry distinction](https://github.com/eliottcassidy2000/math/commit/5157c042e29a922b38e2243b05da7aebbded0c76). The earlier explicit lifetime bounds grow with the index span L. The new (very large) bound grows only with the number of terms, not with their spacing.

Let h_0,...,h_T be a positive literal mixed-rise segment, h_(i+1)=(9h_i+s_i)/8, s_i=0 or1. Take any nonzero integer coefficients c_i supported on this segment with positive and negative masses each <=8. Let u be the largest index in the support and s the number of distinct nonzero terms (s<=16). Define B_0=0, B_(k+1)=20 B_k+32. Then set
 **M_s=16*9^(B_(s-1)).**
If h_u>M_s, the sign of the exact comparison sum c_i h_i equals the sign of sum c_i (9/8)^i, and in particular cannot be zero. This holds for a finite legal rising segment; no hypothesis of an infinite positive orbit is needed. The universal s<=16 threshold is finite but huge, exponent B_15=5518821052631578947216. It is not a practical physical scan limit.

## Uniform sparse rational gap
Normalize by the top index u, and write Q(p)=sum_j a_j p^(l_j), p=8/9, l_0=0<...<l_(s-1), a_j nonzero integer, signed masses at most8. Every nonempty initial prefix polynomial of this form is nonzero at p: after clearing the denominator, reduction mod9 isolates its highest coefficient, whose magnitude <=8 excludes divisibility by9. If all exponents satisfy l_j<=B_j then |Q(p)|>=9^(-B_(s-1)) by its integer numerator.

Otherwise take the first failed bound l_(j+1)>B_(j+1), all earlier l_i<=B_i. The prefix absolute value is >=9^(-B_j). The entire remaining tail has absolute value <=16 p^(l_(j+1)) <16 p^(20 B_j+32) <= (1/2)9^(-B_j), since (9/8)^20>9 and (9/8)^32>32. Thus |Q(p)|>(1/2)9^(-B_j). In every case
 |Q(p)| >= (1/2)9^(-B_(s-1)).
This effective gap is independent of the largest exponent. The finite support and absence of a rational polynomial relation of this coefficient mass are essential; at mass nine the radix relation obstructs it.

## Finite-window transfer
Invert the affine recurrence backwards from h_u. Exactly
 h_i = p^(u-i) h_u - epsilon_i, 0<=epsilon_i<=1,
since each backward step subtracts s_i/9 and the sum of the future geometric weights is <=1. Thus
 sum c_i h_i = h_u Q(p) - sum c_i epsilon_i,
and the final error has absolute value <=8 (positive and negative coefficient masses separately bounded). If h_u>16*9^(B_(s-1)), the first term strictly dominates this error. The sign conclusion follows.

Consequences: any exact equality between at most eight entries on each side of a mixed-rise segment must lie entirely below the corresponding maximum-height ceiling, even if its span was chosen adaptively. A hypothetical infinite mixed-rise segment has a tail that is genuinely B8, not merely B7 or B8 with a potential initial transient for each fixed pattern. Above the uniform threshold every small-sum comparison is ordered exactly as the rational geometric progression. This still permits an infinite exponentially growing tail and proves no forward convergence. The threshold can be improved by a sparse-polynomial separation algorithm but is already an explicit cap independent of span.

Archive parallels: [rational-base fibers](https://github.com/eliottcassidy2000/math/commit/667096e303b485bff4861a4d8849595133dbc354), [Newton branches](https://github.com/eliottcassidy2000/math/commit/6aa19cc3fc452d78b3d5fe143192aa30043c9215), and [physical height mark](https://github.com/eliottcassidy2000/math/commit/3e797b779d16eb40e80ad01ccb222ab109137e1e). The proof uses the highest physical endpoint and finite backward error, not a limiting landing constant.

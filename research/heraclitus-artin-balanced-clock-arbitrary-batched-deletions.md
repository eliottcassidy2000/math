# Arbitrary batches of holes in an optimal balanced clock

This generalizes the [single complementary-hole theorem](https://github.com/eliottcassidy2000/math/blob/20a2649aa37a89256642234bbf7d13aaa0d0fe89/research/riemann-artin-balanced-six-to-eight-missing-state-robustness.md). At n even, n≥10, let M=binom(n,n/2) and d=(n−1)(n−2)/2. Then **every complement-closed set of up to floor(M/(4d)) deleted states** can be omitted, with strictly positive mass on every other balanced state, and optimal worst proper-cut leakage 1/(n−1). For arbitrary named states, close the forbidden set under complementation before applying the bound. At n=12 this allows any two complementary pairs, not just pairs separated by a prescribed distance; at n=16 it allows any twenty-seven complementary pairs. This is a uniform guarantee, not a claim of a sharp largest batch.

## Protect exactly the pair observations

Identify a balanced state with its sign vector s, sum s_i=0. Let V be the span of the constant function and the pair reads s_i s_j on the middle slice, with uniform inner product. Let P be the orthogonal projection in ordinary state coordinates onto V. Each row relation Σ_(j≠i) s_i s_j=−1 holds pointwise. The n such formal relations on the columns (1, pair functions) are independent: their edge coefficients are c_i+c_j, which cannot all vanish unless every c_i=0. Hence dim V≤1+binom(n,2)−n=d. All states have equal diagonal P_ss≤d/M by relabeling; Cauchy–Schwarz for the positive semidefinite projection gives |P_st|≤d/M.

Let F be the set of k forbidden states, θ=kd/M≤1/4; P_F denotes its principal submatrix. The row norm of P_F is at most θ, so the equation

    (I−P_F)c_F = −1_F

has a unique solution with max |c_F|≤1/(1−θ). Extend c by zero and put density ρ=1+(I−P)c relative to uniform. Its density is zero precisely on F: outside F, |(Pc)_s|≤θ/(1−θ)≤1/3. It preserves the total probability and all pair reads by orthogonality. Complementation fixes each function in V and commutes with P_F, so the solution is complement-invariant and every odd cut vanishes. Each pair mean remains −1/(n−1), the unavoidable optimum by exact balance.

For any higher even cut, the old uniform mean has magnitude at most 3/[(n−1)(n−3)] using the usual recurrence j μ_(j−1)+(n−j) μ_(j+1)=0 up to the middle, and complementary cuts have the same magnitude. Its change is bounded by the mean absolute density change. On F the change has magnitude one. Elsewhere it is |Pc|, whose uniform RMS is at most sqrt(θ k/M)/(1−θ), since ||Pc||²=c_F^T P_F c_F≤θ ||c_F||². Thus the change is at most

    (k/M)(1 + sqrt(d)/(1−θ)) ≤ 1/(4d) + 1/(3 sqrt(d)).

Multiply the last bound by n−1: it becomes 1/[2(n−2)] + sqrt(2(n−1)/(n−2))/3. This decreases with n, starts at 9/16 at n=10, and is at most 1−3/(n−3), which increases from 4/7. So the entire change fits in the higher-cut slack. No restriction on the geometry of the holes is used.

The small system on F is the inverse of a diagonally protected Gram block, rather than a switch for one overlap distance. In binary tournament language, if the state masks are retained then the entire pair register is unchanged even though whole masks can be removed in batches. Pair preservation by itself would not control higher cuts; the separate RMS slack argument is essential. This is a finite balanced spectrum problem and not an Artin analytic claim.

# Last-reflection certificates with simplex-number ancestry

The [three-tick mean cap](./littlewood-gilbreath-third-tick-arithmetic-mean-reset.md) is the first nontrivial member of a Pascal family. Take a last reflection at time r. Put a_0=y(r) for the predecessor, a_i for the column i steps farther left at the same time, and y_k=(Δ^k a)_0 for its subsequent heights under adjacent absolute differences. If no reflection follows for d ticks, the current column after its initial reflection and those d subtractions is
```
x(r+d+1) = a_0 − x(r) − sum_(i=1)^d y_i.
```
The same expression is available with any longer nonreflecting tail, followed by the existing parity-suffix subtraction.

## A Pascal bound and a sharp single-ancestor average

For each i≤d,
```
|a_i−a_0| ≤ sum_(k=1)^i binom(i,k) y_k.
```
Indeed (Δ a)_j is bounded by sum_(k=1)^(j+1) binom(j,k−1)y_k, by iterating b_(j+1)≤b_j+(Δ b)_j on each nonnegative row. Sum over j<i and telescope binomial coefficients. Thus if A_i bounds a_i and M_i=max_(1≤k≤i) binom(i,k),
```
x(r+d+1) ≤ floor(((M_i−1)A_0 + A_i)/M_i).
```
For i=1 and i=2 this recovers the grandparent and arithmetic-mean bounds. These coefficient profiles can be sharp with only two ancestral caps. Choose k realizing M_i and a_j=C−δ·binom(j,k)≥0 for 0≤j≤i, take x(r)=0, and assume C>0. The differences after the first row give y_k=δ and all other y_l=0 through i, so the residual height is C−δ. The endpoint is C−M_iδ. This is a literal descending simplex-number profile, not an analogy based on the labels of columns.

## Multiple ancestral caps can strictly improve on every single average

Let λ_i≥0 be chosen with Σ_i λ_i binom(i,k)≤1 for every k≥1 (put binom(i,k)=0 for k>i). In particular Σλ_i≤1. Summing the lower requirements on the charges and subtracting them once gives the valid bound
```
x(r+d+1) ≤ floor[(1−Σλ_i) A_0 + Σλ_i A_i].
```
This is a small linear program in the marked ancestor indices. Keeping binomial rows separately matters: their largest coefficients occur at different places.

For example, take d=4 and caps (120,120,96,96,24). The single-ancestor bounds give at best 104. But λ_2=1/4 and λ_4=1/8 use exactly one unit of each of the first two charge coefficients, and no more than one of each later coefficient. They give **102**, attained by a_j=120−6j−12 binom(j,2), i.e. (120,114,96,66,24). Its charge sequence is (6,12,0,0). From x(r)=0 it reflects once, then ends at 102. This is an exact gain in the local cap model, not a new prime-prefix width assertion.

For an implementation, choose any fixed feasible λ and evaluate its cap expression on the release plateaus of the combined ancestors. Each cap is nonincreasing in time, and the coefficients are nonnegative, so the combination is also nonincreasing. Compare the resulting tail charge via the reverse Pascal pass. Avoid a new restart merely because a different ancestry combination becomes available.
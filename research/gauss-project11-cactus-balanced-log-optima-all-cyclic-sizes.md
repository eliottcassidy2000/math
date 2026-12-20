# Exact cactus price bound on the full log-balanced class

The rotating price construction is optimal at **every size m** among compressed squares with equal log row sums. Pairwise saturation of inverse prices is *not* needed. In particular every circulant square satisfies the hypothesis, extending the [three- and four-name cyclic theorem](gauss-project11-cactus-cyclic-three-four-price-optima.md) to all sizes. For any level weights, the ratio is at most
```
 (1/m) ∑_(r=0)^(m−1) K^(r/m).
```
The rotating schedule with uniform weights attains it. This removes the extra saturation hypothesis from [Weil's balanced-face argument](https://github.com/eliottcassidy2000/abstract-structures/blob/fff604a82a886ff153e42b5a9546c9842420cccb/abstract-concepts/cactus-price-majorization-balanced-log-face.md), while preserving log balance.

For K>1 let d_ij=log_K(T_ij), so d_ii=0, d_ij≥0. The cross-ratio condition gives d_ij+d_ji≤1, and gives the triangle budget
```
 D_ijl = d_ij+d_jl−d_il ≤ 1
```
by comparing rows i,j and columns j,l. For each i,j the equal row sums give ∑_l D_ijl = m d_ij. Now fix i and any k-element subset J of the other names. When summing D_ijl over j ∈ J, split the l index into three parts:
* l∈J: the terms d_ij−d_il cancel, leaving ∑_(j,l∈J) d_jl≤k(k−1)/2 by the inverse-price budget.
* l=i: ∑_(j∈J) D_iji=∑_(j∈J)(d_ij+d_ji)≤k.
* l outside J and different from i: the original triangle bound contributes at most k(m−1−k).

Thus
```
 ∑_(j∈J) d_ij ≤ k(2m−k−1)/(2m).
```
The right side is exactly the sum of the k largest entries in the rotating row. These inequalities prove weak majorization of the row (including its zero diagonal), not necessarily equality of total log mass. Increasing convex functions, in particular exp(log(K)·), preserve the sum inequality under weak majorization. Thus every row mean is at most the rotating row mean. A weighted average of row means bounds the least weighted column mean, completing the price argument. For K=1 the matrix has constant cross-ratios and unit diagonal and row minima, so every entry equals 1.

The proof keeps the nonnegative slack in each pair inequality rather than centering the matrix by assuming d_ij+d_ji=1. It does not control arbitrary squares with unequal log row sums, or imply integral descent.

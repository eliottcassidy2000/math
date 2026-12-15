# Sharing equal Project 11 marks: exact worst-case coefficient surcharge

The [shared-selector source reduction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ea09b5fed1f1f7af3533910e3d8aaea22ed577ef/sources/project11-quotient-sharing-and-explicit-joint-envelope.md) uses the selector envelope B from [M95433](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M95433.lean#L18-L20). Identifying variables can merge monomials. There is a sharp worst-case surcharge when only the original coefficient house and degree budget are known.

Partition old labels into classes C of sizes m_C. If one target monomial has exponents α_C, its source fiber has exactly
```
N(α)=∏_C binom(α_C+m_C−1,m_C−1)
```
possible monomials of the same degree. This is the number of weak exponent compositions inside each class. If each old coefficient has absolute value at most H, then the new coefficient has absolute value at most H N(α); equality is attained by assigning +H on that fiber. For an actual sparse polynomial replace N(α) by the count of source monomials it actually uses in that fiber. Signs and cancellation can then be accounted for exactly if known. For Hermitian or algebraic house norms the triangle estimate also remains valid in each embedding; integral H gives literal attainment on integer coefficients.

## Optimize once even when the window is large

For an ordinary total-degree upper bound D, the exact worst-case multiplier is the maximum of N(α) over Σα_C≤D. No multidimensional search is needed. When a class already has j exponent units, the multiplicative marginal for the next one is (j+m_C)/(j+1). These marginals decrease with j (or are identically one if m_C=1). Take the D largest available marginals across classes, always taking an earlier marginal before a later tied one. This is feasible and optimal: every allocation is a D-element prefix-wise selection, and this selection contains the D greatest factors. A priority queue computes the product in D steps with integer-rational comparisons.

For uniform Witt weight up to T, separate the digit levels j, whose exponent units each cost p^j and have the same class marginals, provided all marked coordinates have the common depth used by the source comparison. A weight-constrained exact multiplier can be computed by the one-budget product recursion over these units; the ordinary D=T bound is valid without optimizing. The exact weighted problem is a separable prefix-constrained knapsack, and ordinary degree gives a robust closed upper bound.

Consequently a sufficient common selector budget on a renamed polynomial is J/B ≥ log(max(1,H))+log N_max, with the *new* B evaluated separately. This surcharge is exact from house and degree data alone, but it does not prove the published consumers share an envelope. The bound applies to the quotient of variable labels; stage synchronization and auxiliary source relations still need their own checks.

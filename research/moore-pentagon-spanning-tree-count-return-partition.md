# One spanning-tree count decodes a hypothetical Moore-57 pentagon return
2026-12-21. Extends [Euler's all-pentagon spectrum theorem](https://github.com/eliottcassidy2000/math/blob/3de12c7dfa96d061df0c4daa2c705155398fed06/research/euler-moore-pentagon-nonflat-spectrum-return-recovery.md) (independently obtained in the same session) and [spanning-tree covariance](https://github.com/eliottcassidy2000/math/blob/1d4c78a239162bd81621d8ea7c688d8c719b2e43/research/moore-spanning-tree-degree-covariance-transfer-current.md).

Conditional on a degree57 graph, each marked pentagon's outer matching return pi acts on 55 sheets. Write c_l for the number of its cycles of length l, so Σ l*c_l=55. Its residual R has 2970 vertices, degree52 and a simple top eigenvalue. The residual nontrivial spectrum has 7^(1454),(-8)^(1245), plus the transformed spectrum -1-lambda of the outer cycle cover of lengths 5l, with one transformed C5 spectrum removed.

Let alpha>1 be the larger root of alpha+alpha^-1=53 and u=alpha^-5. Then the exact number of spanning trees of R is
```
tau(R)=45^1454 * 60^1245/(2970)
       * prod_l (alpha^(5l)+alpha^(-5l)-2*(-1)^l)^c_l
       / (alpha^5+alpha^(-5)+2).
```
Indeed the matrix-tree product over nontrivial eigenvalues gives the 45,60 factors. Each outer cycle contributes det(53I+Adj(C_(5l))) = alpha^(5l)+alpha^(-5l)-2(-1)^l. This follows by factoring 53+z+1/z=(alpha+z)(alpha+z^-1)/alpha and multiplying over all 5l-th roots of unity.

The expression equals a positive constant independent of the return partition times
prod_l (1-(-u)^l)^(2c_l).
Consequently a single spanning-tree count recovers the entire cycle partition, not merely flatness. More strongly, compare two profiles, and let l be the smallest index where they differ. The sign of log(tau_1/tau_2) is the sign of (-1)^(l+1)(c_l(1)-c_l(2)). Proof: the first contribution is 2Δc_l log(1-(-u)^l) with magnitude at least 2u^l/(1+u^l), and sign (-1)^(l+1)Δc_l. All later terms have total magnitude at most 220 u^(l+1)/(1-u), since Σ|Δc_j|<=110. As alpha>52 and u<52^-5, this is strictly smaller than the first contribution. Thus the alternating lexicographic order is exact. No finite rounding or statistical approximation enters.

Among the formal possible partitions of 55, maximum tree count occurs uniquely at 1^55 (flat). Minimum occurs at 2^26 3: minimizing first c1 sets it to zero, then maximizing c2 gives26 because 55 is odd and at least3 must be left over; the remaining 3 is forced. (These are formal profile extremes; whether a graph realizes any of them is open.) The count is therefore a scalar, integer, globally separating readout of the return cycle type. Its alternating sign order mirrors the old tournament converse and parity-seam distinctions, and its determinant product is a cycle-index selection law analogous to the A000568 Dynkin register. This is stronger than the full-spectrum recovery in readout complexity, not a proof of Moore existence.

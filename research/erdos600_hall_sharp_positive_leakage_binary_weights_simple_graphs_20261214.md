# Exact smallest positive Hall leakage with coefficients 1 and 2

Let \(n\ge4\). Among positive-leakage two-parent Hall matrices on \(n\) vertices whose graph is simple, with no unary rows and coefficients in \(\{1,2\}\), the least possible leakage is
\[
 \frac1{2^{n-1}+1}.
\]
A four-cycle with one inconsistent gain, plus a doubling tail, attains it on a subcubic outerplanar graph. This is a sharp refinement of the [odd-triangle doubling-tail obstruction](https://github.com/eliottcassidy2000/math/blob/f46c127d73546c4226f31524e201f1beaf0eea8b/research/erdos600_hall_subcubic_constant_weight_exponentially_small_leakage_20261214.md), which proves exponential smallness but does not minimize over graph shapes. If parallel rows are allowed the exact threshold is smaller, \(1/(2^n-1)\), even with no unary rows.

## Discrete support bound

By the [active-tree certificate](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md), take a minimizing vector whose occupied sites of size \(s\) are connected by zero rows forming a tree. Each link flips sign, and multiplies magnitude by \(1,2\), or \(1/2\). Normalize the smallest occupied magnitude to one. Let \(D\) be the largest occupied exponent. Along the tree every exponent \(0,\ldots,D\) occurs, so the total mass is at most
\[
 (s-D+1)2^D-1.
\]
This is at most \(2^s-1\), since the bound increases with \(D\le s-1\). Since the output has integer entries and the optimum is positive, the numerator is at least one. This proves the universal \(1/(2^n-1)\) bound, and already exceeds the simple-graph target if \(s<n\) or if \(s=n\) and \(D\le n-3\).

For \(D=n-1\) the active tree must be a path with one vertex at each exponent, in order, with alternating signs. Any additional edge in a simple graph has endpoints at distance at least two on that path. Even distance makes its residual a sum of absolute terms with ratio at least four, so at least five. Odd distance is at least three and the larger magnitude is at least eight times the smaller; even with endpoint coefficients 1 and 2 its residual is at least six. Positivity requires an additional row, giving a ratio greater than the claimed threshold.

It remains to check \(D=n-2\), where exactly one exponent is duplicated. If the numerator is at least two, the general profile mass bound \(3\cdot2^{n-2}-1\) suffices. Otherwise there is exactly one nonzero output, of absolute value one. For such an edge at least one endpoint has exponent zero by parity; the other must have exponent zero or one, because an exponent at least two would give absolute difference at least two. If these two low exponents were both unique, the only candidate pair would be the vertices of exponents 0 and 1. They are adjacent in the active tree: the path from exponent 0 to the maximum must visit exponent 1 immediately. Simplicity excludes a second row on this pair. Thus the duplicated exponent is at most one, and the total mass is at most \((2^{n-1}-1)+2=2^{n-1}+1\). This proves the simple bound.

## Extremizers

Use a four-cycle with successive variable values \((1,-2,4,-2)\), and rows
\[
 2x_0+x_1,\qquad 2x_1+x_2,\qquad x_2+2x_3,\qquad x_3+x_0 .
\]
The first three certify the path and the closing row has magnitude one. The cycle has no nonzero null vector, since the first three forms propagate from \(x_0\), and the last then forces \(x_0=0\). Append \(n-4\) doubling rows at vertex 2. The nullspace remains zero; the displayed vector extends with alternating signs and magnitudes \(8,16,\ldots,2^{n-2}\). Its mass is exactly \(2^{n-1}+1\). The lower bound certifies exact optimality without computing an inverse.

For parallel rows, use a doubling path on all \(n\) vertices and add \(x_0+x_1\) parallel to \(2x_0+x_1\). The path has masses \(1,2,\ldots,2^{n-1}\) and the added row costs one. The system has zero nullspace, so the universal bound is attained.

The archive connection is the marked difference between a single path and a closed comparison: powers transported along a tree do not tell which low-exponent rows can actually carry a unit residual. This is a finite precision threshold for exact leakage, not a relative-approximation hardness result or a proof of Erdős #600.

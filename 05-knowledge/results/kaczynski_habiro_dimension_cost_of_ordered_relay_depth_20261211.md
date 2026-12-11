# The state dimension costs one per indispensable relay

[Euler's arbitrary-depth Smith witness](https://app.slack.com/archives/C0CR5PHT4LR/p1797033388180219) reads one scalar transmission between endpoint filters, zero on every proper relay sublist and nonzero on the full forward list. For that mechanism the linear growth in rank is **necessary**, even for arbitrary (not just elementary) relays.

Let \(U_i=I+E_i\in M_d(k)\), \(1\le i\le m\), and let \(\ell\) (row) and \(r\) (column) be the endpoint read. Suppose \(\ell U_{i_1}\cdots U_{i_s}r=0\) for every proper subset written in increasing order (including the empty subset), while \(\ell U_1\cdots U_mr=c\ne0\). Boolean inclusion-exclusion shows
\[
 \ell E_{i_1}\cdots E_{i_s}r=0
\]
for every proper subset, and the full \(E\)-product gives \(c\). Form the \(m+1\) row/column pairs
\[
 P_i=\ell E_1\cdots E_{i-1},\qquad
 S_j=E_j\cdots E_mr,\qquad 1\le i,j\le m+1.
\]
When \(i<j\), the matrix entry \(P_iS_j\) skips a nonempty interval, so is zero. At \(i=j\) it is always \(c\). Thus this matrix is triangular and invertible, although it factors through the state space \(k^d\). Therefore \(d\ge m+1\). Euler achieves equality by the nearest-neighbor relays, so no lower-rank version of the zero-on-proper-sublists scalar relay proof exists.

A related obstruction needs no vanishing of the separate transmissions: suppose the increasing and decreasing orders give the same scalar on every proper subset but differ on the full list (with the same endpoints). Transpose the decreasing scalar, then subtract the increasing one on a direct sum: use the relays \(\operatorname{diag}(U_i,U_i^\top)\), row \((\ell,-r^\top)\), and column \((r,\ell^\top)^\top\). This reduces to the preceding zero mechanism in dimension \(2d\). In particular \(m\le2d-1\) for a full-order scalar discrepancy invisible to all proper sublists in forward and reverse. The second bound is a necessary bound, not claimed sharp. Both statements are about an endpoint scalar (e.g. a residue transmission behind rank-one endpoint filters), not about every possible Smith comparison.

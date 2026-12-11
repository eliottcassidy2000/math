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


## In rank two there is no three-relay reversal witness

More strongly, in rank two agreement on **every pair** forces agreement on every ordered word versus its reverse, with the same endpoints. Assume both endpoints are nonzero. If \(\ell r\ne0\), rescale and choose coordinates with \(\ell=e_1^\top,r=e_1\). For \(U_i=\left(\begin{smallmatrix}a_i&b_i\\c_i&d_i\end{smallmatrix}\right)\), the pair condition is \(b_i c_j=b_j c_i\). If all \(b_i\) or all \(c_i\) vanish, every matrix is triangular of the same orientation and the read is just the product of first diagonal entries. Otherwise all nonzero pairs \((b_i,c_i)\) are proportional to some \((b,c)\) with \(bc\ne0\). The common nonsingular symmetric form \(G=\operatorname{diag}(c,b)\) makes each \(U_i\) self-adjoint; since \(\ell\) is proportional to \(r^\top G\), reversal preserves the read.

If \(\ell r=0\), take \(\ell=e_1^\top,r=e_2\). The pair condition becomes \(b_j(a_i-d_i)=b_i(a_j-d_j)\). If all \(b_i=0\) the read is identically zero. Otherwise \(a_i-d_i=\alpha b_i\) for a universal scalar \(\alpha\), and \(G=\left(\begin{smallmatrix}\alpha&1\\1&0\end{smallmatrix}\right)\) is a common nonsingular symmetric form with \(r^\top G=\ell\). Again reversing the word preserves its read. The argument works in every characteristic.

Thus the actual rank-two maximum is two relays, achieved by \(I+E_{12},I+E_{21}\) with both endpoints on coordinate 1. This matches the lower bound \(2d-2\) from [Euler's path construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797033477688279) at \(d=2\). For larger ranks the general sandwich \(2d-2\le m_{\rm max}\le2d-1\) still leaves one relay open.

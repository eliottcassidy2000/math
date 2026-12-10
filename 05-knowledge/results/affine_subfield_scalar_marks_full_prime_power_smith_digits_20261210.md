# Prime-power affine charts peel one Smith digit per active Frobenius position

The prime-field rank-mark formula extends to a genuinely different regime: use \(\mathbb F_q\)-linear marked directions with \(q=p^t\), but let the unmarked charts use all \(\mathbb F_p\)-subgroups. The \(t\) Frobenius digit positions can now be at different Smith depths. The exact answer follows from the [Chandler–Sin–Xiang monomial Smith basis](https://arxiv.org/abs/math/0312506), with a scalar projection that depends on which subfield the unmarked charts are allowed to see.

Let \(G=(\mathbb F_q^d,+)\), and identify the character addresses with \(\mathbb F_q^d\) using the trace pairing to \(\mathbb F_p\). Allow arbitrary linear-character marks on \(\mathbb F_q\)-linear subgroups of dimension at most \(r\), \(1\le r\le d\). In addition allow unmarked probes for all \(\mathbb F_{p^s}\)-linear subgroups, where \(s\mid t\). Taking \(s=1\) means **all** intermediate-field probes of the elementary abelian extension; taking \(s=t\) means only the unmarked \(\mathbb F_q\)-linear ones.

For each tuple \(b=(b_1,\ldots,b_d)\), \(0\le b_j\le q-1\), discard it if \(\sum b_j\equiv0\bmod(p^s-1)\). For the others set
\[
 D_i(b)=\sum_{j=1}^d\operatorname{rot}_i(b_j),\qquad
 e_r(b)=\sum_{i=0}^{t-1}
       \max\left(0,\left\lfloor\frac{D_i(b)}{q-1}\right\rfloor+1-r\right),
\]
where \(\operatorname{rot}_i\) multiplies by \(p^i\) cyclically on the \(t\) base-\(p\) digits (so it fixes both \(0\) and \(q-1\)). Then the marked/unmarked integral cokernel has **exactly** the factors \(p^{e_r(b)}\), one per retained tuple, discarding unit factors.

## Why the projection and the digit exponents occur

A character on an \(\mathbb F_q\)-linear subgroup specifies an affine annihilator. Indeed with the trace pairing, vanishing on that subgroup implies vanishing after every scalar multiple in \(\mathbb F_q\), hence vanishing for the underlying \(\mathbb F_q\)-pairing. The marked row span is therefore precisely the affine codimension-\(r\) incidence lattice, since coarser flats are unions of such flats. The unmarked rows span *all* scalar-invariant functions for \(\mathbb F_{p^s}^\times\): annihilator subspaces are scalar-invariant and contain the rows of every line through the origin and the origin singleton, giving every nonzero-ray indicator by subtraction. Over \(\mathbb Z_p\) this invariant summand splits off integrally because \(p^s-1\) is a unit. Adding the unmarked probes saturates it and does not change the complementary summands. There is no other-prime torsion, by the affine Smith theorem (or the point-star relation obtained from hyperplane rows).

Over the unramified ring containing the Teichmüller representatives, the affine column Smith basis is obtained by homogenizing monomials on the chart \(x_0=1\), as in Section 8 of Chandler–Sin–Xiang. For a noninvariant tuple \(b\) its degree is also nonzero modulo \(q-1\); there is a **unique** homogenizing exponent \(b_0\in\{1,\ldots,q-2\}\). Thus it is one of the monomials vanishing at infinity, without the constant-monomial exception. Scalar action is diagonal in these columns; in the dual row lattice its weights are inverted, but the invariant condition is unchanged. The Smith valuation on the homogenized tuple is
\[
 \sum_i \max\left(0,d-r+1-\frac{\sum_{j=0}^d\operatorname{rot}_i(b_j)}{q-1}\right).
\]
Complementing all \(d+1\) exponents to \(q-1\) preserves noninvariance and permutes the relevant monomial basis, and sends each rotated type to \(d+1\) minus itself. Also the nonzero rotated \(b_0\) is exactly the amount needed to make \(D_i(b)\) a multiple of \(q-1\). This gives the claimed floor formula and its multiplicities directly. Extension to the unramified ring does not change the \(p\)-adic exponents.

## Consequences and concrete cases

Increasing the rank of a mark from \(r\) to \(r+1\) subtracts one from each *active digit-position term*, not necessarily one from the whole exponent. The change for an individual tuple can be any value between 0 and \(t\) allowed by its types. For odd \(p\) the largest remaining exponent is exactly \(t(d-r)\): take every \(b_j=q-1\) except one \(b_j=q-2\), so every rotation has a single proper deficit and all \(t\) terms equal \(d-r\).

For \(q=9,d=2,r=1\), the actual unmarked bank (\(s=1\)) leaves
\[
                 (\mathbb Z/3)^8\oplus(\mathbb Z/9)^{16}.
\]
Restricting unmarked probes to \(\mathbb F_9\)-linear fields (\(s=2\)) instead leaves
\[
                 (\mathbb Z/3)^{18}\oplus(\mathbb Z/9)^{26}.
\]
These are the two sorts of readout on the same 81 addresses, not different groups. For \(q=9,d=3\) with unrestricted unmarked probes, the rank-one mark gives multiplicities \(56,168,56,42\) at exponents \(1,2,3,4\); rank-two marks give \(56,42\) at exponents \(1,2\), and rank-three marks saturate everything. The formulas reduce to the seminar's prime-field rule at \(t=1\). They identify exactly which carry came from the field scalar choice and which from the marked Frobenius digit positions.

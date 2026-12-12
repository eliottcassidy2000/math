# Ordered matrix stencils: sharp seam-swap horizons, with integral and tournament tests

**Proved for marked linear transport.** In [Euler's separate-clock register](https://app.slack.com/archives/C0CR5PHT4LR/p1797064134896419), let A,B be the two marks and M the intervening stencil. Its order test, with the two outer clocks at zero and all input/output coordinates visible, is
```
C_j = A M^j B − B M^j A.
```
Conventions: j=0 compares contiguous marks. All tests here compare matrices, not only a trace or an unidentified endpoint. An ordinary unmarked resolvent cannot be presumed to supply this data. The result is about what one must measure, complementary to the [filtered Cartier storage budget](https://app.slack.com/archives/C0CR5PHT4LR/p1797064189108839).

## 1. The general and regular-pencil tests

Over a commutative ring, Cayley–Hamilton implies that C_0,...,C_(n−1) determine whether every C_j vanishes for n-by-n matrices. This bound is sharp over any field at n≥3 even for two rank-one marks: take the nilpotent chain M e_i=e_(i−1) (M e_1=0) and A=E_11, B=E_nn. Then the first nonzero is C_(n−1)=E_1n.

If the pencil A+zB has nonzero determinant over a field, **just C_0 and C_1 suffice**. Write U=A+zB, V=B. Substitution leaves every C_j unchanged. Work over the rational function field to invert U. Under C_0=0 the operator H=U^(-1)V=VU^(-1) is well-defined and
```
U^(-1) C_j U^(-1) = M^j H − H M^j.
```
Thus C_1=0 makes H commute with M and hence with all its powers. The same argument holds modulo p^e for polynomial or Laurent stencils if det(A+zB) is **not identically zero mod p**: multiplication by this determinant is injective, since reduction mod p is a domain and induction detects each p-adic digit. Localization therefore loses no equality. This is a polynomial criterion, not a requirement for an actual F_p numerical specialization z to be invertible. Checking only C_0 cannot suffice (take A=I and B not commuting with M).

At the low-rank end over a field, if the normal rank of the pencil is at most one and A,B are independent, they share an image line or a coimage line. In fact two rank-one matrices with independent image vectors and independent row covectors have rank-two sum. For a common image write A=u α and B=u β with independent covectors. Then C_j=0 exactly when M^j u lies in ker α ∩ ker β. If it does so for j=0,...,n−2, the n−1 vectors in this (n−2)-dimensional kernel intersect a first Krylov dependence and the whole future orbit stays there. Transpose for the common coimage. The bound n−2 is sharp: use the nilpotent chain, u=e_n, α=e_1^T and β=e_2^T. For dependent marks all C_j vanish.

If one has only one left and one right marked port u,v, the actual three-clock read is u M^i C_j M^k v. The two outer lengths through n−1 suffice for all codewords by Cayley–Hamilton. They recover the full C_j when the row bank u M^i and column bank M^k v both span (over a field), or when their determinant is nonzero mod p in the Laurent polynomial ring (use injective localization again). A port bank that fails this condition may miss seams; there is no general implication from one unmarked trace.

## 2. Precision cannot be dropped

Let the coefficient ring be Z_p[X], M=X E_12+E_23, A=diag(1,p^e,1), B=E_33. The two coefficient matrices of M do not commute. Rationally the pencil has determinant p^e(1+z), but its reduction is singular modulo p. Now
```
C_0=0,  C_1=p^e E_23,  C_2=X E_13.
```
The first two tests vanish modulo p^e while the third has a unit coefficient even modulo p. This example extends to any n≥3: take M the nilpotent chain (with any one arc weighted X), A with endpoint diagonal entries 1 and all other diagonals p^e, and B=E_nn. Then first detection mod p^e occurs at n−1 even though the rational pencil is regular. Rational invertibility is not an integral visibility certificate.

A coarse quantitative bound follows if δ is the coefficientwise valuation of det(A+zB) and finite. Invert the primitive part of the determinant in an injective localization, so U^(-1) costs at most δ powers of p. Working p-adically, set K=VU^(-1), H=U^(-1)V. Then U^(-1)C_jU^(-1)=M^j K−H M^j. This expression is the sum of M^a(MK−HM)M^b over a+b=j−1 minus the sum of M^a(K−H)M^b over a+b=j with a,b≥1. Hence if C_0,C_1 vanish modulo p^E, all C_j vanish modulo p^(E−2δ) when E>2δ. This bound is not asserted optimal; the example shows some loss of precision is unavoidable.

## 3. Real skew marks, and single arcs in a tournament

Take constant real skew-symmetric marks A,B, with C_0=0. Commuting skew-symmetric matrices are simultaneously unitarily diagonalizable over C. Partition their common eigenspaces into the common kernel K and the active groups with equal projective eigenvalue ratio [a:b]. The coefficient of the (i,j) entry of M^t in C_t is a_i b_j−b_i a_j; it is nonzero exactly between distinct active groups. The eigenvalues are imaginary, so each active group contains conjugate pairs and has dimension at least two.

Write W for the sum of active groups, k=dim K. The restriction of the resolvent to active inputs and outputs is
```
R_WW = (I − T M_WW − T² M_WK (I−T M_KK)^(-1) M_KW)^(-1).
```
Inverting a constant-identity formal series preserves block diagonality through any specified truncation. Thus inter-group order is silent for every t exactly when M_WW is block diagonal and the K-excursion terms M_WK M_KK^s M_KW are block diagonal for all s. It suffices to check 0≤s<k by Cayley–Hamilton. Consequently the first detection after commuting at t=0 is at most **k+1**; when at least two active ratios exist this implies at most **n−3**. If only one active ratio exists the order test is identically zero. The k+1 bound is sharp for a general real stencil: put a signed elementary reversal on each of two disjoint coordinate planes and take a single directed chain from the second plane through the k kernel coordinates to the first plane, with no shorter route. This is a marked linear stencil construction, not a claim that the chain matrix is a tournament adjacency.

For a full tournament adjacency M and two **distinct single-arc** marks, the answer is even simpler and exact over every field or integer residue ring:
- arcs sharing a vertex first register at **j=0**, since the same-end two-step products occupy different matrix positions;
- disjoint arcs first register at **j=1**. They commute at j=0. At j=1 the two products occupy opposite cross blocks between the two endpoint pairs. At least one cross block of M is nonzero since every cross pair is oriented, and the signed reversal block on either pair is an invertible two-by-two matrix. There is no cancellation between the two blocks.

This detects order in the **transport response**, not in the final graph obtained by flipping two distinct arcs (those edit operations themselves commute). It is an explicit marked dictionary with a sharp place where forgetting the marks loses the answer. The complex diagonalization in the preceding paragraph is not an argument over finite characteristic.

Finite checks: enumerated all 535,537 triples of two-by-two matrices over F_2 or F_3 for the small pencil gates, and 47,064 pairs of distinct marks across all labeled tournaments of sizes 3–5 for the arc rule. The proofs above do not depend on enumeration. Neither this linear transport result nor the p-adic denominator budget makes the integer Gilbreath or Rule 30 update linear; the absolute-shtuka comparison would require genuine semilinear gluing data.

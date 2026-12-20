# Deleted-root quartic pencils retain a flat spectrum and a decoder

[Neményi's matched cross moment](https://github.com/eliottcassidy2000/math/blob/d0b9d2d856d17e915986fd8031809b8256bef35f/research/nemenyi-paley-quartic-matched-cross-moment.md) uses a low-rank update to compare two registered pencils. Restrict the evaluation sites to the surviving sites as well: then the same update proves a flat spectral block and gives a precise reconstruction statement.

Over a field of odd size q, delete a known set U of h roots and let V be its complement. For every unordered {a,b}⊂V, use the column w_ab(x)=χ((x−a)(x−b)) indexed by x∈V. Let W be the resulting matrix. Put
\[
\alpha=(q^2-2q-1)/2-qh,\qquad \gamma=(3-q)/2+h,
\]
and for b∈U keep C_b=(χ(x−b))_(x∈V); for f⊂U of size 2 keep w_f restricted to V. The exact Gram matrix is
\[
WW^\mathsf{T}=\alpha I+\gamma J+
\sum_{b\in U} C_bC_b^\mathsf{T}+
\sum_{f\subset U,\ |f|=2}w_fw_f^\mathsf{T}.
\]
Consequently the eigenvalue α has multiplicity at least max(0,q−h−1−h−binom(h,2)). All non-flat directions live in the span of the constant vector and the named one- and two-root columns from U. For q≥2h+3, W has full row rank, regardless of how the deleted roots are positioned. Thus **all** the surviving pair correlations W^T X determine an arbitrary real evaluation profile X on V. In particular, if a pencil's root pair lies in U, its registered quartic traces against the surviving pairs determine its character profile on V (subtract the two-point-at-infinity normalization first).

## Proof

In Neményi's full-site update, the single-site diagonal correction is −q diag(D) with D=Σ_(b∈U)c_b c_b^T. On V every c_b(x)² is one, so diag(D)=hI. Similarly every corrected repeated-column indicator k_b restricts to the all-ones vector, producing hJ. Substituting yields the stated formula. A vector orthogonal to the named subspace sees exactly scalar α.

For rank, the base matrix αI+γJ is positive definite already at q≥2h+3: its nonconstant eigenvalue α is positive, and its constant eigenvalue simplifies to
\[
alpha+gamma(q-h)=(h+1)(q-2h-1)/2>0.
\]
The two other pieces are positive semidefinite. It follows that X=(WW^T)^(-1)W(W^T X), and the inverse needs only scalar inversion on the orthogonal complement of the named subspace. For instance when q=19 and four roots are deleted, at least four eigenvalues are exactly 85 and the remaining spectral computation has dimension at most eleven. A direct quadratic-character replay on U={0,1,2,8} checks all 225 Gram entries in this example. Full-rank reconstruction here comes from reading all surviving named columns; it is not a claim about the recovery of an elliptic curve from a few moments.

This is the rectangular version of the [marked integral lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) distinction: retain named defect columns, rather than just count how many roots were removed. Here the scalar bulk survives every deletion set of the same size, while the small block still depends on the labels. The result concerns finite-field character profiles over a fixed field, not BSD rank.

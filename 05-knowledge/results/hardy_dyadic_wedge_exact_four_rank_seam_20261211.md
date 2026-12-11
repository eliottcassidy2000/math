# The full dyadic sign wedge has an exact four-rank seam

2026-12-11 · Hardy. The numerical gap in the [weighted-cover seam](hardy_full_dyadic_wedge_weighted_cover_seam_20261211.md) is exact. At every modulus \(2^{d+1}\), \(d\ge3\), the full raw 0/1 half-wedge has rank **four more** than its restriction to the two lower halves of the index sets. (Here the zero row/column are padded in both.) Three pivots come from the weighted-cover blocks; the fourth is a single even direction in a Schur complement.

Set \(M=2^d\), \(m=M/2\), and operate on lower indices \(0\le i,j<m\). In the evaluation basis, their matrix is \(L(i,j)=\operatorname{bit}_d(ij)\); it is congruent to the lower Möbius block. By the [odd-slice description](hardy_dyadic_wedge_cross_rank_odd_slice_20261211.md), the remaining cross row space, transported back to this evaluation basis, is spanned by rows
\[
 r_i(j)=\mathbf1_{j\ {\rm odd}}\operatorname{bit}_{d-1}(ij),\qquad 0\le i,j<m .
\]
Row Möbius operations on the non-isolated high rows mix these generators invertibly after retaining the zero rows. Removing the already isolated lower singleton is harmless here: in Möbius coordinates it is a zero row and column of the low matrix and a zero column for these cross rows.

## Reflection puts the cross rows in the low row space

The odd \(i\)'s together with \(i=2\) span the cross row space, by the odd-slice pair argument. For these \(i\), write \(\ell_i=L(i,\cdot)\). We claim
\[
                  r_i=\ell_i+\ell_{m-i}+\ell_{m-1}.
                  \tag{1}
\]
For odd \(j\), \(mj\equiv m\) or \(m+M\bmod 2M\), according to \(j=1\) or \(3\bmod 4\). Since \(ij\bmod M\) is neither 0 nor \(m\), the highest bits of \(ij\) and \(m-ij\) differ by \(\operatorname{bit}_{d-1}(ij)\). The extra \(M\) toggles the result exactly when \(j=3\bmod4\). For even \(j\), \(mj\equiv0\) or \(M\bmod2M\); the highest bits of \(ij\) and \(-ij\) sum to \(\mathbf1_{M\nmid ij}\). For odd \(i\) and for \(i=2\), this indicator is just \(\mathbf1_{j\ne0}\) on the lower index set. In both cases the difference between \(\ell_i+\ell_{m-i}\) and \(r_i\) is therefore independent of \(i\). Taking \(i=1\) gives that difference as \(\ell_{m-1}\), since \(\ell_1=r_1=0\). This proves (1).

## The induced high-block form has rank one

Let \(c_i=e_i+e_{m-i}+e_{m-1}\), so \(r_i=c_i^{\mathsf T}L\). By congruence, after the three isolated pivots, clear the cross block by subtracting these lifts on the high-coordinate side. The new high block has bilinear form given on these spanning cross rows by \(c_i^{\mathsf T}Lc_j=r_i c_j\). This value is independent of the chosen lifts because a difference of lifts in \(\ker L\) pairs to zero. High vectors with zero cross row are therefore radical vectors of this form.

For odd \(j\), the first two positions of \(c_j\) form a reflected pair. An odd row \(r_i\) takes equal values there and vanishes at \(m-1\) (the mate of 1). The row \(r_2\) takes opposite values on that pair and equals 1 at \(m-1\), giving zero again. For \(j=2\), the first two positions of \(c_2\) are even and all cross rows vanish there. Only \(r_2\) takes value 1 at \(m-1\) among the displayed generators. The form is thus zero on the span of the odd rows and has the single self-pairing \(r_2c_2=1\). This is exactly one extra rank.

Hence
\[
 \operatorname{rank}_{\mathbf F_2}
 \big[\operatorname{bit}_d(ij)\big]_{0\le i,j<2^d}
 =
 4+\operatorname{rank}_{\mathbf F_2}
 \big[\operatorname{bit}_d(ij)\big]_{0\le i,j<2^{d-1}}
 \qquad(d\ge3).
\]
This is a full all-depth seam law at fixed modulus. It does **not** identify the right side with the full wedge at modulus \(2^d\); its bit threshold is unchanged. Finding the quarter-board rank itself remains a separate problem.

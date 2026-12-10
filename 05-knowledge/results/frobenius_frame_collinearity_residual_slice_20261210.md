# Two moving marks: a one-coordinate collinearity decoder

[Gauss's frame controls](https://github.com/eliottcassidy2000/math/commit/ee4a8392d558a443e0b925b743e8d8c13c421825) exhibit new three-row determinant depth with fixed lower data. On a slice obtained by fixing three coordinates, the possible depths and their entire census are exact. This is a slice theorem, not a classification of global fibers after those three coordinates also vary.

Normalize the frame in dimension 3 to the coordinate points and \((1,1,1)\). Write the two moving marks as \((1,u,v)\) and \((1,w,z)\), fixing \(u,v,w\) and varying \(z\in R=\mathbf Z/p^a\). Assume \(u\) and \(u-1\) are units. All one- and two-moving-row minor valuations in the lower table that depend on \(z\) are precisely the clipped distances to
\[
                    0,\quad 1,\quad v,\quad vw/u .
\]
Indeed the four relevant linear forms are \(z,z-1,z-v,uz-vw\); the other one- and two-row coordinate minors are fixed. The three-row determinant with the all-ones mark is \((u-1)(z-c)\), where
\[
                    c=1+(v-1)(w-1)/(u-1).
\]
Its valuation is the distance to a new center which the lower table need not read.

## Exact depths and counts

Prescribe the four lower valuations. If one is \(a\), the slice is empty or a single point. Otherwise let \(L\) be their maximum. If compatible, all admissible \(z\) lie in the same radius-\(p^{-L}\) residue ball \(B\) modulo \(p^L\). The constraints of depth \(<L\) are constant on \(B\); those of depth \(L\) exclude the children of \(B\) containing their centers. Thus the full allowed set is \(B\) minus those children. Let \(b\ge1\) be the number of surviving children.

- If \(c\notin B\), every admissible \(z\) has the same collinearity depth \(v_p(c-B)<L\).
- If \(c\in B\) but its child is deleted, all \(b\,p^{a-L-1}\) admissible points have depth \(L\).
- If \(c\)'s child survives, exactly \((b-1)p^{a-L-1}\) points have depth \(L\); each depth \(k=L+1,\ldots,a-1\) has \((p-1)p^{a-k-1}\) points; and depth \(a\) has one.

The proof after determining the allowed ball is just counting residues with fixed valuation relative to \(c\) in its one child. In particular, if every lower entry is a unit and the determinant-zero center is not among the forbidden residues mod \(p\), every positive collinearity depth from 1 through \(a\) occurs, with exact geometric counts at positive depth. For Gauss's \(p=7\) example \(u=2,v=3,w=3\), the four centers reduce to \(0,1,3,1\), while \(c=5\). The theorem gives all higher depths at once, and each of the positive-depth points keeps the lower table unchanged. There is no further projective identification because the marked frame fixes the chart.

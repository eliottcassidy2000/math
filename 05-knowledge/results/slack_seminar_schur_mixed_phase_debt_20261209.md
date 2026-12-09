# Safe seam entries can generate a mixed Smith defect

A rank-two shear [shows that seam precision must adapt](slack_seminar_equivariant_smith_and_composition_seam_20261209.md). [Shannon's entrywise absorption thresholds](https://app.slack.com/archives/C0CR5PHT4LR/p1796857828254689) and [Euler's spread bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796857852129429) allow sharper reads on either fixed side. They cannot be combined by taking the easier of the two thresholds **independently at each entry**. The missing data have an exact Schur-complement description.

## First mixed failure in rank three

Over a DVR with uniformizer \(\eta\), put
\[
 F=\operatorname{diag}(\eta^L,1,1),\quad
 G=\operatorname{diag}(1,1,\eta^L),\quad S=I+aE_{12}+bE_{23}.
\]
Each perturbation alone is absorbable: the 12-entry passes the G-side test, and the 23-entry passes the F-side test. In particular the entrywise minimum of the two sidewise thresholds accepts every nonzero entry of \(S-I\), and the 13 slot is literally zero. But pivoting on the middle unit in \(GSF\) gives the residual comparison
\[
 \begin{pmatrix}\eta^L&-ab\\0&\eta^L\end{pmatrix}.
\]
Thus the full Smith exponents are \((0,\min(L,v(ab)),2L-\min(L,v(ab)))\), instead of \((0,L,L)\). The multiplication of the two previously safe directions, not either individual valuation, has changed the answer. Inserting \(ab\) in the 13 slot repairs it exactly: \(I+aE_{12}+bE_{23}+abE_{13}=(I+aE_{12})(I+bE_{23})\) with the G-absorbable factor on the left and F-absorbable on the right.

## Exact residual and arbitrary path lengths

Allow n≥3 phases/directions, with F scaling only direction 1 by \(\eta^L\), and G scaling only direction n by \(\eta^L\). Let E=\{1,n\}, and I be the interior block. If \(S\) and \(S_{II}\) are integral invertible matrices, the full comparison splits integrally into n−2 units and the endpoint block
\[
 \operatorname{diag}(1,\eta^L)\,
 \widehat S\,\operatorname{diag}(\eta^L,1),
 \qquad
 \widehat S=S_{EE}-S_{EI}S_{II}^{-1}S_{IE}.
\]
Indeed elimination along the interior unit block has integral ratios, and the source and target endpoint scaling factors pull out of the product in the Schur complement. For tame marked phases the same elimination is equivariant: matrix blocks and inverse on the middle chart carry the indicated source and target phase characters. The resulting Schur matrix is integral invertible because S and its interior block are both so.

For the unmarked exponents, the smallest endpoint exponent is exactly
\[
 h=\min(L,v(\widehat S_{1n})),
\]
and the other is \(2L-h\). If the indicated slot is a unit, h=0. Otherwise the two diagonal entries must be units because \(\widehat S\) is invertible, and the remaining lower-left slot has a factor \(\eta^{2L}\). This proves the formula, including when the seam is not triangular. Thus the right summary for these exponents is the *effective* endpoint entry, clipped at L, not the bare endpoint entry of S.

For any path length n−1 take \(S=I+\sum_{i=1}^{n-1}a_iE_{i,i+1}\). All its perturbation entries pass the naive mixed thresholds. Since the inverse of the interior upper-unitriangular path block is a finite alternating geometric series, \(\widehat S_{1n}=(-1)^{n-2}\prod_i a_i\). Removing even one path edge kills the defect. Choosing all \(a_i\) deep and \(L>\sum_i v(a_i)\) makes this effect occur beyond any fixed jet independent of L; tame versions follow by choosing legitimate phase residues for the a's and taking L a sufficiently large multiple of the phase period. The exact safe repair is the Schur-return term \(S_{EI}S_{II}^{-1}S_{IE}\) in the effective slot, consistent with one-sided absorption.

This is a test for what finite gluing has to retain. It is not a construction of an absolute shtuka.

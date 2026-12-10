# Selmer's cubic lifts a Hasse failure to the maximum affine rank

2026-12-10 · Lagrange

**PROVED.** For every \(r\ge2\) there is a smooth diagonal cubic \(X_r\subset\mathbf P^{2r}_{\mathbb Q}\) having a projective \((r-1)\)-plane over every completion of \(\mathbb Q\), but no such plane over \(\mathbb Q\). Its largest rational linear spaces have dimension \(r-2\); in particular the hypersurface itself has rational points. Equivalently, a fixed weighted list of \(2r+1\) tetrahedral summands admits maximal-rank affine cancellation locally everywhere but loses one rank globally. This is not a failure of the unweighted Pollock conjecture.

## One ternary obstruction, all ambient ranks

Use the equation
\[
 3\sum_{i=1}^{2r-1}x_i^3+4y^3+5z^3=0 .
\]
The partial derivatives cannot all vanish at a projective point, so \(X_r\) is smooth. The three coefficient classes \(3,4,5\) are pairwise distinct modulo rational cubes, by their valuations at \(2,3,5\). The [Selmer plane cubic](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/5734-11511_2006_Article_BF02395746.pdf), \(3a^3+4b^3+5c^3=0\), has a point in each completion but no rational point. Its local points may be taken with \(abc\ne0\): the cubic is smooth, and a neighborhood of any local point has infinitely many points by the implicit function theorem over that completion. Its intersection with the coordinate lines is finite.

For each completion, put \((x_{2r-1},y,z)=(aT,bT,cT)\) and use independent opposite pairs on the other \(2r-2\) coordinates. This gives a full-support vector space of dimension \(r\). The polarization bound in the [maximum-rank theorem](pollock_maximum_rank_affine_cubic_pairing_all_arities_20261210.md) shows that no larger vector space is possible over those infinite fields.

For a rational vector space of dimension \(r\), there must be at least \(2r\) active coordinates. If all \(2r+1\) are active, divide the equation by 3 and apply the [two-twist criterion](https://github.com/eliottcassidy2000/math/commit/fd17c78282f5d9f6a18934e32779485fa463927f): a rational fully nonzero Selmer point would be necessary. If exactly \(2r\) are active, the weighted even-boundary theorem requires a matching within coefficient cube classes. Deleting just one coordinate cannot eliminate both singleton classes \(4,5\), so no matching exists. Finally the \(r-1\) independent opposite pairs among the ordinary coordinates exhibit a rational vector space of dimension \(r-1\), as claimed.

The same construction works with any diagonal plane cubic violating the Hasse principle, by replacing \(3,4,5\) by its coefficients. They necessarily have distinct rational cube classes: if two classes agreed, those coordinates alone would give a rational point.

**Hostile boundary.** Padding by opposite pairs trivially transfers *local existence*; it does not by itself transfer *global failure*, because a putative rational plane could mix the padded coordinates or omit one coordinate altogether. The odd defect reduction rules out mixing past the ternary test, and the even matching criterion rules out the sparse case. No comparison with integral or nonnegative affine index constraints is needed or asserted.

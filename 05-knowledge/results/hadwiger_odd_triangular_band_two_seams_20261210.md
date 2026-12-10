# Two edge deletions are sharp for an odd triangular cylinder

2026-12-10 · Lagrange

**PROVED.** For odd \(m\ge5\), the two-row cyclic triangular band can be realized injectively in the plane after deleting exactly two edges. Delete one horizontal edge on each boundary row at the two positions specified below. The two surviving rigid strips must be glued by a reflection across an oblique line, not by choosing lattice representatives of the original quotient. Thus the two-deletion lower bound per band in the [triangular-torus argument](hadwiger_triangular_torus_contact_deletions_20261210.md) is sharp on every odd band. In particular no argument treating each band independently can replace that bound by three.

The [marked seam formula](hadwiger_triangular_quotient_median_seam_formula_20261210.md) and its [dilation law](hadwiger_marked_seam_dilation_law_20261210.md) constrain lifts to an already marked lattice. Here the analogue of the [two-depth readout](https://github.com/eliottcassidy2000/math/commit/e307c0d3f1f5e4e7b630a12608aa0e4c61c3b014) is that one compatibility test (the two pivots' distance) permits a gluing, but checking actual vertex coordinates is still essential: one isometry collapses the strips and the other does not.

## Cut the two boundary rows at opposite phases

Write \(m=2j+1\), \(j\ge2\), put \(\rho=e^{\pi i/3}\), and use the band with rows \(A_i,B_i\), horizontal edges on both rows, rungs \(A_iB_i\), and diagonals \(B_iA_{i+1}\), all indices modulo \(m\). Delete \(A_0A_1\) and \(B_jB_{j+1}\). The absent faces are \(A_0 B_0 A_1\) and \(B_j B_{j+1} A_{j+1}\). The consecutive surviving triangles split into two strips, sharing only the pivot labels \(B_0\) and \(A_{j+1}\). Every surviving edge lies in one of these strips: the two cut faces each have their two other edges covered by the adjacent intact faces.

Unwrap the first strip with \(B_0=0\). Its sites are
\[
 P=\{0,1,\ldots,j\}\ \cup\ \{1-\rho,2-\rho,\ldots,j+1-\rho\}.
\]
The second pivot is \(v=j+1-\rho=m/2-i\sqrt3/2\). For the other strip, unwrap using \(B_m=0\); its rows in this temporary frame are \(B_i=i-m\) and \(A_i=i-m-\rho\) for \(i=j+1,\ldots,m\). Reflection \(z\mapsto-\overline z\) takes its sites onto \(P\), and sends its two pivots to \(0,v\), but also identifies every other pair of corresponding sites. Instead **follow** that map by reflection across the line through \(0,v\), keeping \(P\) as the first strip. This puts the second strip on the reflected patch \(P'\) and preserves both pivot identifications.

## Only the pivots meet

Put \(L=m/2\) and \(d=\sqrt3/2\), so \(v=L-id\) and \(P\) lies on the horizontal lines of heights \(0,-d\). Reflection in the pivot line is \(z\mapsto(v/\overline v)\overline z\). Its image of each horizontal line is nonhorizontal. The upper line meets its own image only at the pivot \(0\), and the lower line meets its own image only at \(v\).

For the cross intersection, reflecting the integer upper-row point \(x\) puts it at height \(-d\) only if
\[
 -\frac{2Ld}{L^2+d^2}x=-d,\qquad
 x=\frac{L^2+d^2}{2L}=\frac{m^2+3}{4m}.
\]
This is not an integer for \(m\ge5\), since integrality would force \(m\mid3\). The two cross-intersection checks are equivalent by reflecting back. Thus \(P\cap P'\) consists of the two pivots only. Each strip retains all its own physical unit contacts, and the union is injective. The earlier one-deletion obstruction proves optimality.

For even \(m\) the usual open strip gives an upper bound of three deletions. This note makes no claim about whether another two-edge pattern works there. Nor does the odd-band gluing automatically extend to a two-dimensional triangular torus, where adjacent bands have to agree on an entire row.

# Pythagorean corner packing, curvature, and the untouched Leech coordinate

The [prior shell result](../lattice_pointed_shells_liu_golden_boundary_20261201/README.md) separates scalar norm counts from directions. Here an explicit Pythagorean dissection separates volume from directions, and the Leech octads give an exact test of when deleting untouched coordinates restores balance. These are distinct invariants, each computed on its own object.

## 1. A Pythagorean tetrahedron that a box cannot absorb by scissors

For a positive integral Pythagorean triple \((a,b,c)\), take the box with side lengths \(a,b,a\), and the corner tetrahedron \(T\) spanned by the three axis edges from one corner. Its volume is \(a^2 b/6\). The edges away from that corner have lengths \(c,c,a\sqrt 2\). This applies to the [area-840 triple](../triple_15_112_113_20261201/ARITHMETIC.md) \((15,112,113)\), giving tetrahedron volume 4200, and to \((3,4,5)\), giving volume 6.

In Euclidean three-space, use the [Dehn–Sydler invariant](https://arxiv.org/abs/2502.03380)
\[
D(T)=\sum_e \ell_e\otimes[\theta_e]\quad\text{in }\mathbb R\otimes_{\mathbb Q}(\mathbb R/\pi\mathbb Q).
\]
All but one edge have rational length. Apply to the first tensor factor a rational-linear functional taking 1 to 0 and \(a\sqrt2\) to 1. The result is \([\theta]\) for the equal-leg diagonal. Its dihedral cosine is \(a/\sqrt{a^2+2b^2}\), obtained from the slanted plane with normal \((1/a,1/b,1/a)\) and the coordinate plane \(y=0\). If \(\theta/\pi\) were rational then \(2\cos 2\theta\), already rational, would be an integer because it is a sum of roots of unity. For this acute angle that would force \(\cos^2\theta\in\{1/4,1/2,3/4\}\), or \((a/b)^2\in\{2/3,2,6\}\), none a rational square. Thus \(D(T)\neq0\). It follows that volume-matched cuboids cannot be cut and reassembled into \(T\), since the cuboid has only right dihedrals. This is a Pythagorean family within the older [cuboid/Dehn comparison](../cuboid_dehn_s112.out), not a test based solely on integer face diagonals.

**Exact packing consequence.** Six copies have the volume of the original box but cannot pack inside it, in *any* orientations. A six-copy packing of equal volume would cover the box (a missing point of the box has a relative neighborhood of positive volume), giving \(0=6D(T)\). For copies placed at the box corners along its axes, the maximum is **four**. In unit-box coordinates a corner copy occupies points of \(\ell^1\) distance at most 1 from its corner; two interiors meet exactly at corner Hamming distance 1. An independent set of the cube has size at most four by its parallel-edge perfect matching, and even parity attains four. The leftover is the central tetrahedron spanned by the four odd corners, of volume one-third of the box. To see the dissection, the plane through the three neighboring odd corners cuts off each even corner; the central tetrahedron has relative determinant 2 and disjoint interior from those four pieces, so the volumes exhaust the box. Its three pairs of opposite edge lengths are \(c,c\), \(c,c\), and \(a\sqrt2,a\sqrt2\); its Dehn invariant is exactly \(-4D(T)\). This leaves the feasibility of five in arbitrary orientations open.

**Balls are a third question, not a third polyhedral scissors class.** For \(\ell=(a,b,a)\), put \(S=\sum_i\ell_i^{-2}\). The largest ball inside \(T\) has radius
\[
r_T=\frac{1}{\sum_i\ell_i^{-1}+\sqrt S},
\]
while that of the box has radius \(\min_i\ell_i/2\). The tetrahedron ball center \((r_T,r_T,r_T)\) is tangent to the three coordinate faces and slanted face. For any ball of radius \(r\), its center must have coordinates at least \(r\) and slanted-face distance at least \(r\), giving the matching upper bound. The box and \(T\) have a common circumsphere of radius \(R=\tfrac12\sqrt{\sum_i\ell_i^2}\). The smallest ball covering \(T\) is actually smaller, of radius \(\sqrt{R^2-1/(4S)}\). Project the common center orthogonally onto the slanted face: the projection lies inside that face since its barycentric coordinates are \(\tfrac12(1-\ell_i^{-2}/S)>0\); it is the face circumcenter. The origin lies inside the face's ball, since the squared distance from origin to that center minus the face circumradius squared is \(-1/S\). An acute triangular face forces at least its circumradius. For a box the opposite corners force the full radius \(R\). Curved balls are not members of the usual finite polyhedral Dehn–Sydler group, so these radius statements do not apply the scissors classification to spheres.

## 2. The four-corner partition survives curvature; the six-copy volume equality does not

Take a centered box in projective coordinates with the same three coordinate widths, in the Klein chart for negative curvature, Euclidean chart for zero, and gnomonic chart for positive curvature. Here “box” means the projective image of the coordinate box, not a claim that all its curved dihedrals are right. Work close enough to zero curvature that the whole box is in the chart. Planes still cut geodesic pieces, and coordinate reflections are isometries. The four-corner dissection and axis-parity packing cap therefore survive in all three geometries.

At curvature \(K\) in dimension three the projective-chart volume density is \((1+K|x|^2)^{-2}\); differentiating the sphere/hyperboloid normalization with centered coordinates gives metric determinant \((1+K|x|^2)^{-4}\). For the uniform Euclidean box, the mean squared centered coordinate in width \(\ell_i\) is \(\ell_i^2/12\). In the uniform corner tetrahedron it is \(\ell_i^2/10\): in unit coordinates from the corner the first two moments are \(1/4,1/10\). The volume share is consequently
\[
\frac{\operatorname{Vol}_K(T)}{\operatorname{Vol}_K(\mathrm{box})}
=\frac16\left(1-\frac{K}{30}\sum_i\ell_i^2+O(K^2)\right).
\]
For small negative curvature six copies fail by **volume alone**. In the Euclidean case they fail by **Dehn** despite equal volume. For small positive curvature they pass the volume test but the four-corner cap remains; this is not a claim that six arbitrary placements exist. At fixed curvature the [Schläfli identity](https://arxiv.org/abs/math/0001176) relates volume variation to length-weighted dihedral variation; it does not transplant the Euclidean Dehn–Sydler sufficiency criterion to curved space. This gives a metric analogue, not an identification, of the earlier [5/6/7 curvature switch](../hidden_compositions_5_6_7_eleven_20261113/README.md).

## 3. What \(4,8,10-1\) means, and what the Leech octads do with it

The numbers 4, 8, \(10-1=9\) are **squared radii**, not Pythagorean sides. At 4 and 8 the binary parity lattice's vectors use one or two coordinates, with their supports uniformly distributed. At 9 the first coordinate is forbidden and all nine others are used. The 512 unit-sign vectors are exactly the vertices of a nine-dimensional cuboid (a cube) in that coordinate hyperplane. Its moment matrix is \(512\,\mathrm{diag}(0,1,\ldots,1)\), not a 2-design in dimension ten, but it is a 2-design in its own span. The two earlier radii cannot detect which direction goes missing at 9. For the lattice's unit-ball packing the determinant (covolume) is 512, so the density is the unit ten-ball volume divided by 512; only norm 4 contacts are actual tangencies.

The [repo's previous Golay chart](../square_sum_345_leech_divisor_balance_20261130/README.md) and the [classical coordinate construction](https://arxiv.org/pdf/2102.08163#page=2) give a much more symmetric control. In the Leech normalization with minimum squared norm 4, an octad contributes 128 signed vectors with eight entries of absolute value \(1/\sqrt2\), subject to even sign parity. First moments and off-diagonal second moments cancel within each octad. Conditioning on a set of \(t\) coordinates being **zero** selects octads avoiding those coordinates. The Steiner system \(S(5,8,24)\) gives the following exact counts, independent of the choice of pinned set up to the indicated multiset.

| Zeros pinned | Surviving octads | Octad incidence at unpinned coordinates |
|---:|---:|---|
| 0 | 759 | 253 at each of 24 |
| 1 | 506 | 176 at each of 23 |
| 2 | 330 | 120 at each of 22 |
| 3 | 210 | 80 at each of 21 |
| 4 | 130 | 52 at each of 20 |
| 5 | 78 | 32 at three coordinates, 33 at the other sixteen |

For a selected \(j\)-set with \(j\le5\), the number of octads containing it is \(\lambda_j=\binom{24-j}{5-j}/\binom{8-j}{5-j}\) by double counting. Inclusion–exclusion on the pins gives both columns of the table through \(t=4\). At \(t=5\) it gives 33 minus the number of octads containing the pins and the queried coordinate. There is exactly one octad through the five pins, so the three coordinates completing that octad are precisely the low-incidence ones. For signed-vector moments, multiply every incidence by 64. At a single pin this gives 11,264 in each surviving coordinate and zero at the pinned coordinate. The other Leech minimal-vector families behave differently: the all-nonzero family vanishes under any pin, and the two-coordinate vectors add a uniform diagonal on the surviving coordinates. In particular the complete minimum shell with one zero pin contains \(4\binom{23}{2}+506\cdot128=65,780\) vectors, with diagonal 11,440 in each of the 23 surviving coordinates. With five pins even the complete shortened shell is anisotropic within its span: the two-coordinate family adds the same amount everywhere and cannot repair the octad difference of 64.

Thus the untouched direction in the parity example is not always a loss of internal balance. In the Leech zero sections balance persists, after restricting to the active span, through four pins; the fifth pin first selects a genuine three-coordinate exceptional set. Like the Dehn functional on the one irrational length channel, the marked test detects information not present in a scalar volume or shell count. Neither test substitutes for the other.

Run `node verify.js` for the extended Golay enumeration, exact incidence table, Pythagorean checks and cube packing cap.

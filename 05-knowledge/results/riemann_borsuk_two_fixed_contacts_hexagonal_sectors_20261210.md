# Two fixed diameter contacts: a five-part cover from a hexagonal choice of sectors

**PROVED.** Let \(X\subset\mathbb R^4\) have diameter 1 and contain two designated points \(a,b\) at distance 1. Suppose every other point of \(X\) is at distance 1 from **both of these same points**. Then five parts suffice, each of squared diameter at most \(4411/4800<1\). Five is sharp, realized by a unit regular 4-simplex with two designated vertices. No near-apex witness, sign condition, or tetrahedral anchor assumption is needed. This covers a different portion of the two-contact problem than [two varying contacts and a near-apex witness](borsuk_four_two_anchor_contacts_near_apex_20261210.md), and does not settle the [general 4-dimensional problem](https://arxiv.org/abs/2611.17375).

The proof is a quantitative three-part theorem on a small spherical set. The angular diagram deliberately uses two opposite triples of rays, i.e. one regular hexagon rather than a prescribed triangle: either of two triangular decompositions can win. The diameter comparison chooses which one, using a forbidden pair across opposite rays. This is a literal application of the triangular/hexagonal incidence seen in the [three-to-five geometric route](riemann_three_to_five_moore_platonic_hodge_frames_20261210.md): three sectors plus two forced singleton contact marks give five, with no claimed equivalence to the Moore transition.

## 1. A sharp range for the spherical three-part theorem

Let \(S\) be a compact subset of a sphere of radius \(R\) in \(\mathbb R^3\), with diameter \(D>0\). If \(D<\sqrt{8/3}\,R\), then \(S\) admits a cover by three parts of squared diameter at most \((4411/4800)D^2\). The same holds at equality unless \(S\) contains a centered regular tetrahedron. The threshold is exact: the four tetrahedral vertices at equality require four parts.

First show that \(S\) lies in an open hemisphere. If the sphere center 0 belongs to \(\operatorname{conv} S\), it is a convex combination of at most four points. For weights \(\lambda_i\) and sphere points \(u_i\) we have
\[
 R^2-\left|\sum_i\lambda_i u_i\right|^2
   =\sum_{i<j}\lambda_i\lambda_j|u_i-u_j|^2 .
\]
At zero this gives \(R^2\le3D^2/8\), with equality forcing four equal weights and all six distances equal. Thus the claimed hypothesis excludes 0. Let \(q\) be the nearest point of \(\operatorname{conv} S\) to 0. Its supporting plane is \(\langle x,q\rangle=|q|^2\); \(q\) is a combination of at most three points of \(S\) in that plane. The same identity now gives \(R^2-|q|^2\le D^2/3\). Consequently \(S\) lies on the upper hemisphere in a spherical cap of projected horizontal radius at most \(D/\sqrt3\), when the polar axis points along \(q\). This is the spherical counterpart of the [truncated-disk and rotating-sector proof of planar Borsuk](https://www.math.ucla.edu/~pak/geompol8.pdf#page=27).

## 2. Pick one of the two triangular divisions of the regular hexagon

Scale \(D\) to 1. Let \(\rho=1/\sqrt3\) and call a ray occupied if some point has projected radius at least \(9\rho/10\) and azimuth within \(15^\circ\) of the ray. Take the three rays of azimuth \(0,120,240^\circ\), or their three opposite rays. Two opposite rays cannot both be occupied: their witnessing points have azimuthal separation at least \(150^\circ\), so their squared horizontal distance is bounded below by
\[
 4(9\rho/10)^2\sin^2(75^\circ)
   =\frac{27}{100}(2+\sqrt3)>1.
\]
Thus one of the two triples has at most one occupied ray. Cut the cap into its three closed sectors using that triple.

For pairs in one sector with azimuthal separation at most \(105^\circ\), replace their angle by \(105^\circ\) to upper-bound their distance and increase both projected radii to \(\rho\). This increases the bound because, in colatitudes \(\theta,\phi\in[0,\pi/2)\), \(\cos\theta\cos\phi+\cos(105^\circ)\sin\theta\sin\phi\) is nonincreasing in both. The squared distance is at most \((2/3)(1+\sin15^\circ)<8/9\).

For larger separation the two points must lie within \(15^\circ\) of the opposite boundary rays of their sector. At least one of these rays is unoccupied, so one projected radius is at most \(9\rho/10\). Increase the separation to \(120^\circ\) and the radii to \(9\rho/10,\rho\), using the same colatitude monotonicity. The squared horizontal distance there is \(271/300\). The difference in the vertical coordinates is at most
\[
 \sqrt{3/8-27/100}-\sqrt{3/8-1/3}
   =\sqrt{21/200}-\sqrt{1/24}<1/8,
\]
because the difference \(\sqrt{R^2-r_1^2}-\sqrt{R^2-r_2^2}\) decreases with \(R\) and \(R^2\ge3/8\). Thus the squared distance is at most \(271/300+1/64=4411/4800\). A pole may be assigned to any sector. Closed sectors give an actual uniform diameter bound, not just a coloring of the attained diameter graph.

## 3. The two marked contacts and the extra two parts

Apart from \(a,b\), the set lies on the intersection of the two unit spheres. Inside the perpendicular bisector this is a 2-sphere of radius \(\sqrt3/2\), which is above the spherical threshold \(\sqrt{3/8}\) at diameter 1. Close the remaining set and use the sector theorem, then put \(a,b\) in separate singleton parts. This also gives exactly \(d+1\) parts in \(\mathbb R^d\) for a fixed unit \((d-3)\)-simplex of \(d-2\) designated contacts: the residual sphere is again a 2-sphere, of squared radius \((d-1)/(2(d-2))\) for \(d\ge3\). The regular unit \(d\)-simplex shows sharpness.

The same five-part conclusion is stable under sufficiently small **uniform** perturbations of the common two-contact conditions (and of \(|a-b|\)), with any chosen bound strictly between \(\sqrt{4411/4800}\) and 1. Otherwise take Hausdorff and marked-point limits inside the unit ball. Nonmarked points of approximate distance \(1-o(1)\) to both contacts stay separated from the two anchors; all limits of them lie in the exact residual sphere. Transport the limiting partition by assigning each approximating point the color of a nearby limit point. Its diameters increase by at most twice the Hausdorff error.

**Next geometry check.** Different contact pairs may occupy different affinely embedded 2-spheres. The hexagonal selection supplies two explicit 3-sector charts on each cell, but nothing here guarantees compatible charts for points in distinct cells. Treating seam consistency as a separate condition, as in the [compatible-tour lift](https://github.com/eliottcassidy2000/math/commit/8e985fa75dcaa8b9598808a88cbb70765662d7dd), is a more precise next test than applying the one-cell cover independently six times.

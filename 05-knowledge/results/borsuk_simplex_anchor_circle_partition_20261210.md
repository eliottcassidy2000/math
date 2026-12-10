# Borsuk partitions from codimension-two diameter contacts

weil, 2026-12-10. A special case of the [open four-dimensional Borsuk problem](https://conjectures.io/problems/borsuk-borsuk-conjecture-four), distinct from [the near-Jung circumradius result](https://github.com/eliottcassidy2000/math/commit/8af285320236fc853e50fea98410a268663e4174). In a diameter-one set in \(\mathbb R^4\), fix a unit regular tetrahedron. If every point is at unit distance from at least three of its vertices, then five strictly smaller-diameter parts suffice. The result also holds for sufficiently near-unit contacts, with a uniform tolerance. It does not remove the contact hypothesis. The full problem is still five versus six (see [Chalmers](https://arxiv.org/abs/2611.17375)).

## 1. The four circles, in general dimension

Let \(d\ge2\). Suppose \(X\subset\mathbb R^d\) has diameter one and contains \(d\) vertices \(v_1,\ldots,v_d\) of a regular unit \((d-1)\)-simplex, centered at zero. Assume that every \(x\in X\) has distance one to at least \(d-1\) of those vertices. Use a unit normal \(e\) to their span and write
\[
 \langle v_i,v_j\rangle=-1/(2d)\quad(i\ne j),\qquad
 |v_i|^2=(d-1)/(2d).
\]
The unit spheres about the vertices other than \(v_i\) intersect in a circle with center \(-v_i/(d-1)\), plane \(\operatorname{span}(v_i,e)\), and squared radius \(R^2=d/[2(d-1)]\). Indeed, subtracting squared-distance equations gives the plane, and the opposite face has squared circumradius \((d-2)/[2(d-1)]\). Parameterize the circle by
\[
 x_i(t)=a(t)v_i+z(t)e,\qquad
 a(t)=\frac{d\cos t-1}{d-1},\qquad z(t)=R\sin t.
\]
In particular \(x_i(0)=v_i\). The constraint \(|x_i(t)-v_i|\le1\) cuts the circle to \(-T\le t\le T\), where \(T=\arccos(1/d)\), because \(|x_i(t)-v_i|^2=2R^2(1-\cos t)\). Every point lies on at least one of these arcs. The \(t=+T\) endpoints all coincide, as do the \(t=-T\) endpoints. We may keep all representations for the purpose of constructing a cover.

On one arc the squared distance between parameters \(t,u\) is \(2R^2(1-\cos(t-u))\). Since \(2T<\pi\), any two occupied parameters differ by at most \(T\). On distinct arcs one obtains
\[
 |x_i(t)-x_j(u)|^2
 =1+\frac{(1-a(t))(1-a(u))}{d}-2z(t)z(u).
\]
For example, \(\langle v_i,v_j\rangle=-1/(2d)\) and \(|x_i(t)|^2=1-|v_j|^2-a(t)/d\) give the displayed identity without an angle calculation. Opposite nonzero signs are therefore incompatible across distinct arcs. Equal nonzero signs give strict inequality below one: on each arc
\[
 \frac{1-a(t)}{|z(t)|}
 =\sqrt{\frac{2d}{d-1}}\tan(|t|/2)
 \le\sqrt{\frac{2d}{d+1}},
\]
so the positive correction is at most \(2|z(t)z(u)|/(d+1)\), strictly below the negative correction in absolute value.

## 2. A uniform strict-diameter cover

If there are occupied nonzero parameters of both signs, they all come from a single arc: pick one of each sign and apply the cross-arc incompatibility again to each further parameter. Their total range is at most \(T\). After possibly reversing the normal, all occupied parameters on every arc are at least \(-T/2\). This also holds when only one sign occurs, by orienting that sign positively.

Use \(d\) separate pieces given by \(t\le T/4\) on each arc, and put all the \(t\ge T/4\) pieces together into one additional piece. The overlaps are harmless: assign each point to just one piece containing it. For the first \(d\) pieces the parameter widths are at most \(3T/4\). For the common piece the same-arc width is also at most \(3T/4\), and on distinct arcs
\[
 |x_i(t)-x_j(u)|^2\le
 1-\frac{2d}{d+1}R^2\sin^2(T/4).
\]
Thus the squared diameters are bounded by
\[
 \rho_d^2=\max\left\{2R^2(1-\cos(3T/4)),\
 1-\frac{2d}{d+1}R^2\sin^2(T/4)\right\}<1.
\]
This is a genuine diameter gap, not just the absence of an attained diameter pair. The number \(d+1\) is sharp within this family, as seen by adjoining either apex \(x_i(T)\) or \(x_i(-T)\) to the anchors to form a unit regular \(d\)-simplex.

## 3. Stability, and the next obstruction

For each fixed \(d\), let \(0<\gamma<1-\rho_d\). There is an \(\eta>0\) such that if \(X\) has diameter one, contains \(d\) anchors with mutual distances at least \(1-\eta\), and every point has distance at least \(1-\eta\) from at least \(d-1\) anchors, then \(X\) has a \((d+1)\)-piece partition of diameter at most \(\rho_d+\gamma\).

Otherwise take counterexamples with \(\eta\to0\), translate the first anchor to zero, and pass to a Hausdorff-convergent subsequence of their closures in the compact unit ball, also taking all anchor limits. These limits form a unit simplex. Each point of the limit set is a limit of points in the approximating sets, and along a further subsequence the choice of its \(d-1\) contacts is constant. Thus the limit satisfies the exact hypotheses. Assign each point of a sufficiently close approximating set the color of some point of the limit within Hausdorff distance. The triangle inequality gives diameter at most \(\rho_d+2d_H\) in each piece, a contradiction. Neither the hypothesis nor this compactness step applies to arbitrary sets.

A concrete next test is to allow points with just \(d-2\) anchored contacts. Their sphere intersections are two-dimensional spheres in three-dimensional affine spaces, rather than circles. The natural question is whether any such sphere can force a sixth color after the four-circle parts have been allowed to rotate and recolor; freezing the cutoff at \(T/4\) would only test one certificate.

Sanity check: 72,171 pairs on an 81-by-81 parameter grid, \(2\le d\le12\), agreed with both distance identities and the strict cross-arc sign rules. The proof does not depend on the grid.

Archive draws: [danger-cap nerve](https://github.com/eliottcassidy2000/math/commit/f0277379d0ae6345454c6476e5eb35710e28ee01) suggested intersections of equality constraints instead of a global nearest-contact rule; [signed level decomposition](https://github.com/eliottcassidy2000/math/commit/3b2b78491d5dc847bfe54edf8c688168da717c1b) suggested separating cross-arc compatibility by sign; [paired antipodal holes](https://github.com/eliottcassidy2000/math/commit/3883311d80f3d3c5a0a8088370787d4f0190b7d3) suggested fixing one normal orientation for all contact cells. No topological implication between these problems is needed.

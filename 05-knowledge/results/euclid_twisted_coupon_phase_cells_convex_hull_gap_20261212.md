# An exact convex program on each phase cell, but no global convexification

The [quenched phase-Gram law](https://github.com/eliottcassidy2000/math/commit/8bbb89e7ecf957a00d069b105dc021a55e7c5154) is also a convex optimization dictionary. Let F(G) be its cost, and let phi_i^* be the ordinary convex conjugate of the clipped residual penalty. Fenchel duality gives
\[
 F(G)=\max_{\lambda\ge0}\{-\tfrac12\lambda^TG\lambda-\sum_i\phi_i^*(-\lambda_i)\}.
\]
Indeed take the conjugate of the penalties applied to G^{1/2}z, then eliminate z by completing the square. The penalties are finite continuous convex nonincreasing functions, hence only nonpositive dual arguments apply. The formula remains valid when G is singular. It makes F convex in the matrix and decreasing under entrywise increases of G (when both matrices are feasible).

For piecewise-constant continuous carriers, change-point differences cut the phase torus into finitely many cells. Each cell's G is affine in the phase vector, so its image is a polytope C with vertex matrices G_v. By convex-concave minimax on this compact C,
\[
 \min_{G\in C} F(G)=\max_{\lambda\ge0}
 \{-\tfrac12\max_v\lambda^T G_v\lambda-\sum_i\phi_i^*(-\lambda_i)\}.
\]
Thus one phase cell can be certified by a weighted alignment of its vertices, even when its best phase is fractional. But one must minimize over cells, not take the hull of all cells.

## Nine cells give a strict global-hull gap

Take the antiperiodic nine-bit masks (0,18,40) used in the phase-Gram note. Let d=(d12,d13,d23) denote pairwise Hamming distances in units of one bit interval and keep the first phase fixed at zero. On the 18 by 18 joint phase torus each unit square splits along its same-slope diagonal; d is affine on each of the resulting 648 triangles. Every vertex has sum at least 8. The raw list of vertex types with sum 8 is
\[
 (2,2,4),(2,3,3),(3,2,3),(2,4,2),(4,2,2),(3,3,2).
\]
No cell contains the balanced triple (8/3,8/3,8/3). In fact the only cell faces on the plane sum=8 that are not single points lie in the triangle spanned by (2,2,4),(2,3,3),(3,2,3), or on the segment joining (3,3,2) to (4,2,2). In the former the third coordinate is at least 3, in the latter it is 2. These claims can be replayed with the following Python, with no nonlinear optimization:

    def orbit(x):
        for _ in range(18):
            yield x
            x = ((x << 1) & 511) | ((x >> 8) ^ 1)
    B,C = list(orbit(18)),list(orbit(40))
    def d(i,j):
        b,c = B[i%18],C[j%18]
        return b.bit_count(),c.bit_count(),(b^c).bit_count()
    faces = set()
    for i in range(18):
        for j in range(18):
            for V in (((i,j),(i+1,j),(i+1,j+1)),
                      ((i,j),(i,j+1),(i+1,j+1))):
                W = {d(*v) for v in V}
                assert min(map(sum,W)) >= 8
                faces.add(frozenset(w for w in W if sum(w)==8))
    P = {(2,2,4),(2,3,3),(3,2,3)}
    S = {(3,3,2),(4,2,2)}
    assert set.union(*(set(f) for f in faces)) == P|S|{(2,4,2)}
    assert all(len(f)<=1 or f<=P or f<=S for f in faces)

Nevertheless the global convex hull contains (8/3,8/3,8/3), by averaging (2,2,4),(2,4,2),(4,2,2). For equal b>1/sqrt(2), let v=(2-sqrt(2(1-b²)))/b. The sum-of-carriers Jensen/Cauchy bound in the phase-Gram note gives hull cost at least 81v²/98, attained at this equicorrelated point. Equality requires maximal total Gram sum (distance sum 8), all three projections equal v (the scalar minimizer is unique and zero total penalty then forces every projection >=v), and the tilt parallel to the carrier sum (equality in Cauchy–Schwarz). At such a tilt the three projections are proportional to row sums of G; equality therefore requires three equal distances. The actual compact phase set does not contain that point. Its exact exponent is consequently strictly greater than the globally convexified exponent, even allowing fractional phases. Within-cell convexification is exact; across-cell convexification can buy an unattainable statistical discount.

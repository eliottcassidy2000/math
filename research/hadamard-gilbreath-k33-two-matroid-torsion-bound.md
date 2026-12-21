# Two-matroid bound for the five-label K3,3 fork

The [planar five-label constant](https://github.com/eliottcassidy2000/math/blob/d56e00c141bb81f62b5eeeabbf4fc3f232392e5e/research/hadamard-gilbreath-five-label-planar-torsion-bound.md) is 3/4096; the only nonplanar competitor is K3,3. Its upper constant improves from 1/1296 to **sqrt(3)/2304**, now a factor 16sqrt(3)/27 (under 1.027) over the sharp planar construction.

Fix all nine route weights a_e. By separate linearity, the absolute determinant of the circulation read is maximized by assigning one pure oriented A4 root to every route, rather than a convex combination. Write C for an integral circulation basis of K3,3 and R for the reduced incidence matrix of the resulting root-edge graph on five labels. Both have minors 0 or ±1. Cauchy–Binet followed by Cauchy–Schwarz with a common weight gives
```
|det(C diag(a_e) R^T)|²
 ≤ det(C diag(a_e) C^T) det(R diag(a_e) R^T).
```
The first factor is at most S⁴/81 by averaging over the K3,3 edge symmetry. The root-edge graph has at most nine distinct edges, so after merging parallel weights it is missing at least one of the ten edges on five labels. The second factor is therefore at most 3S⁴/256 by the weighted triangular bipyramid extremum. Use S≤m/2+O(1) and take square roots.

The sharpened obstruction reads the same route weight in *both* matroids: one from gluing physical paths, the other from labels. Allowing the matroids independent weights would discard this equality. What remains to resolve the unrestricted constant is the compatibility of these two systems of bases, not the separate graph bounds. This is a finite mask result.

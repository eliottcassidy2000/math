# Full weighted Voronoi law for mandatory Artin walls

Continue [the limiting law for mandatory-wall rounding](https://github.com/eliottcassidy2000/math/blob/68af9a43519dd89dfba6f79414a26fb109921ed4/research/hardy-artin-mandatory-wall-rounding-limiting-law.md). There are m segment masses L_i>0, with S=sum L_i. Under the cited rational independence assumption, the scaled third-order surcharge has the law of squared distance from a uniform point in the zero-sum torus to its integer lattice, with weighted quadratic form sum x_i²/L_i. Its mean for *any* number of walls is
```
( sum_i 1/L_i + (m-2)/S ) / 12 .
```
The essential maximum is
```
( sum_i 1/L_i - (m mod 2)/S ) / 4 .
```
An exact cube sampling rule gives the full law, not only its small-radius behavior.

## The Voronoi cell is a projected cube

Write w_i=1/L_i, r=(L_1,...,L_m), H={sum x_i=0}, and P(u)=u-r(sum u_i)/S. This is the weighted orthogonal projection onto H. The lattice is Λ=H ∩ Z^m. Test the cell at zero against the vectors e_i-e_j. These root vectors suffice: every z in Λ is a sum of unit transfers from its *negative* coordinate sites to its *positive* sites. The weighted scalar products of all those transfer vectors are nonnegative (they can share a source or a sink, never with opposite roles). Consequently 2<x,z>≤sum over transfers of their squared norms≤||z||² whenever each root test passes.

The root tests say w_i x_i−w_j x_j≤(w_i+w_j)/2 for every i,j. This is exactly the condition for a common shift t with `−1/2 ≤ x_i+t L_i ≤ 1/2` for all i: the lower and upper endpoints of the possible t intervals must overlap. It follows that the Voronoi cell is P([-1/2,1/2]^m). As a check the m=2 law recovers the one-wall CDF and K/12.

## Uniform sampling, mean and maximum

Choose an index J with probability L_J/S. Set U_J=−1/2 and sample the other U_i independently uniform on [-1/2,1/2]. Then P(U) is uniform on the Voronoi cell. In fact every line of direction r through the cube first enters through one of the m lower facets, except at a set of measure zero. Their projected interiors are disjoint, each is the image of a constant-density facet under a linear bijection, and their relative volumes are proportional to L_J. For the volume ratios one can use ordinary Euclidean volume on H: project the basis e_i, i≠J, whose oriented minor relative to the basis e_i−e_m has absolute determinant L_J/S. Equivalently one can compute the facet flux in the direction of r, proportional to its J-th component.

The sampled surcharge is exactly
```
sum U_i^2/L_i - (sum U_i)^2/S .
```
Conditional on J, the expected first term is sum w_i/12+w_J/6 and the expected numerator of the second is (m+2)/12. Averaging uses E[w_J]=m/S and gives the announced mean. For the maximum the projected squared norm, a convex quadratic, attains its maximum over the cube at a cube vertex. There the first term is sum w_i/4, and the numerator of the second is minimized by making the sign split as balanced as possible. This gives the maximum, attained on the compact cell; it is essential because every neighborhood of a cell vertex has positive relative measure in the cell.

Two different one-twelfths are at play. The [scalar mass-lattice fine-tick result](https://github.com/eliottcassidy2000/math/blob/e7dae696bc77b6d67cf702fdd141eec05b04115a/research/artin-mass-lattice-sharp-high-resolution-one-twelfth.md) averages a sawtooth over a fine lattice of slopes. This wall result averages a projected cube with a different balance condition and a geometric correction (m−2)/S. The laws concern scalar allocation, not the original uniform-bin arithmetic.

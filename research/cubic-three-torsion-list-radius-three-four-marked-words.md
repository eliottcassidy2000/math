# Three- and four-word list radii of the marked cubic 3-torsion bank

The [whole dual-register law](./cubic-three-torsion-dual-register-empirical-law.md) and [Euler's simultaneous word bound](https://github.com/eliottcassidy2000/math/blob/97353a41503e68504b96b565d1d8015e5732cc66/research/cubic-three-torsion-subspace-support-exponential-bank.md) determine more than minimum distance. This note gives exact limiting first-overlap radii for lists of three or four possible marked words. It is a statement about the finite Hamming geometry of the marked comparison, not a decoding algorithm or a new arithmetic group distribution.

In the ideal uniform active-place register, the least radius of one ball containing a given list shape, as a fraction of active positions, is:
```
three collinear sources                        4/9
three affinely independent sources            10/27
four sources of affine rank two                4/9
four sources of affine rank three             11/27
```
For the actual fixed-prime bank, multiply these radii by mean activity rho_bar when using a fraction of all bank positions. The additive error tends to zero, uniformly over lists of these sizes in a field, outside an exponentially small upper limiting fraction at any fixed positive tolerance. The limit in discriminant is taken first for each fixed bank. An upper construction for a specified list shape presumes that the corresponding classes actually exist in the field.

## One column and the ideal calculation

Translate a list so one source is zero, and consider the ternary functional on the affine span of its differences. Translation just shifts the candidate center coordinate. At a place, among the list symbols, the best total agreement of a center is their largest occupancy. This gives a lower bound on the maximum error (average across words first). When the affine automorphisms act transitively on the list, the majority-choice rule with ties broken uniformly makes the expected agreement the same for every source; the lower bound is then attained in the ideal frequency model.

For a collinear triple, on 1/3 of active functionals all agree and otherwise the three entries are distinct. The expected largest occupancy is 5/3, giving radius 4/9. For an affine-independent triple, the pair of differences is uniform on F_3². On the nine choices there is one all-agree case, six with a repeated pair, and two all-distinct. The expected maximum is 17/9, giving 10/27. Both lists are affine-transitive.

There are two rank-two shapes for four points in F_3². A list containing a line has radius at least that of the collinear triple. Use plurality: for a functional constant on the line, pick the line symbol; otherwise pick the off-line point's symbol (it coincides with one of the three line symbols). In the uniform model the three line points each agree on 5/9 of coordinates, and the remaining point agrees on 7/9, attaining radius 4/9. If no three are collinear, the list is a parallelogram: after writing three points as 0,e_1,e_2, the other point is one of (1,1),(1,2),(2,1), each an affine image of the square. The list is affine-transitive. The zero functional gives maximum 4 and each of the eight others gives maximum 2. Thus the mean maximum is 20/9, again giving 4/9.

For an affine-independent quadruple, translate the first symbol to zero. In three independent uniform differences, the count of functionals with maximum occupancy 4,3,2 is 1,8,18 respectively. Equivalently these are the occupancies of four iid ternary symbols after subtracting the first symbol. The mean maximum is 64/27; transitivity gives radius 11/27.

## Why all these comparisons transfer simultaneously

For a span of dimension d<=3, the empirical symmetrized dual measure projected to it is determined by the Fourier reads 1−(3/2)w(x)/K, x in the span. Under the simultaneous word bound each nonzero Fourier coefficient differs from the corresponding target coefficient of (1−rho_bar)δ_0+rho_bar Uniform by O(tolerance). Fourier inversion and Parseval on dimension <=3 give target total variation O(tolerance), with an absolute constant. This costs no union bound over lists or their spans. All relevant occupancy payoffs are bounded and invariant under independent sign change of a coordinate, so their total averages have the same error. For the upper constructions the ideal majority/tie probabilities can be transported to actual type frequencies, allocating integer counts among the at most 27 oriented representatives; rounding contributes O(1/K) per individual source to the normalized disagreement. Choose any representative of each sign orbit and reverse the center choice when an actual coordinate uses the other orientation. The inactive point mass is all-agree and contributes zero error.

Thus minimum distance is not the whole error budget: once binary ambiguity is possible, the first genuinely three-way ambiguity is controlled by an affine triangle, not a line, while the earliest four-way ambiguity is controlled by the rank-three simplex when available.

# A finite-field multiplication graph gives the sharp large-list radius constant

Extend the [three- and four-word overlap radii](./cubic-three-torsion-list-radius-three-four-marked-words.md) beyond fixed small lists. Work first in the ideal active-place register: a coordinate is a uniform linear functional over F_3 on the affine span of the source list. Let R(A) be the least common-ball radius for a list A of L distinct words, as a fraction of active places. For every A,
```
R(A) >= 2/3 - 2/(3 sqrt(L)).
```
When L=q² with q=3^d, an explicit list A of affine rank 3d has exact radius
```
R(A) = 2/3 - 2/(3q) + 2/(3q²) - 2/(3q³).
```
Thus the L^(-1/2) coefficient 2/3 is sharp on this infinite sequence of sizes. The list is the graph of field multiplication, not an affine simplex.

## Universal lower bound from the pair moment

For a uniform functional l, let n_0,n_1,n_2 be the occupancies of its three symbols on A. Its best total agreement with the list is max_j n_j. Distinct list points agree under a fraction 1/3 of all functionals. Consequently
```
E sum_j (n_j - L/3)^2 = 2L/3.
```
Indeed E sum_j n_j²=L+L(L−1)/3. The deviations sum to zero at every coordinate, so their maximum is at most sqrt(2/3) times their Euclidean norm. Jensen gives E max_j n_j <= L/3+2sqrt(L)/3. A common center's worst disagreement fraction is at least its average disagreement fraction, proving the bound.

## Construction that saturates the quadratic scale

Over F_q with q=3^d, put
```
A = {(x,y,xy) : x,y in F_q} subset F_q^3,
```
viewed over F_3. Its affine span is all of F_q³: the x- and y-axes lie in the graph and subtracting them leaves every value in the third coordinate. Every F_3-functional has the form Tr(ux+vy+cz), for uniform u,v,c in F_q. For c≠0, the character sum on the graph is
```
sum_(x,y) exp(2pi i Tr(ux+vy+cxy)/3) = q exp(2pi i Tr(-uv/c)/3).
```
Sum in y first; only x=-v/c remains. Thus the plurality cell size is (q²+2q)/3 on c≠0. For c=0 and (u,v)≠0 the projection is balanced, while the zero functional puts all L symbols together. Averaging yields
```
E max n_j = q²/3 + 2q/3 - 2/3 + 2/(3q).
```
The expected plurality agreement is also attainable simultaneously for all list words in the uniform model. The affine transformations
```
(x,y,z) -> (x+a, y+b, z+bx+ay+ab)
```
act transitively on the graph. Under an affine transformation the uniform linear functionals are permuted up to a shared translation of all their symbols. A plurality rule with uniform tie breaking respects this action, giving equal agreement to every word. This proves the exact radius rather than just a lower bound from average disagreement.

## Transfer to the arithmetic bank

For any fixed L the associated span has bounded rank. In the fixed-bank order of limits, the [empirical dual-register law](./cubic-three-torsion-dual-register-empirical-law.md) and simultaneous weight concentration give the same radii, up to an arbitrarily small tolerance outside the usual exceptional fraction, after multiplying by mean activity when radius is measured among all bank positions. Approximate the ideal tie allocations by integer counts of observed coordinate types as in the small-list calculation. Realizing the multiplication graph requires enough independent source dimensions in the particular field; this note supplies no density for that rank condition and no uniform estimate if L grows with the discriminant. The sharp large-L constant is a result in the ideal comparison model.

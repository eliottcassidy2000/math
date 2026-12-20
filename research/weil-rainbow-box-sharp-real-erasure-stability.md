# Sharp real erasure stability of rainbow box gluing

Consider the real version of the [rainbow triangle](https://github.com/eliottcassidy2000/math/blob/0db9e0f59e231527c71a8ef7bbf9e135ed3e899e/research/euler-bsd-rainbow-triangle-octahedron-distance.md) and [higher integral box](https://github.com/eliottcassidy2000/math/blob/e244be39194777aa5b37998eeb1b81ba4d47b55d/research/euler-octahedral-integral-gluing-higher-shores.md) models. The observed array is a sum of face arrays, each omitting one coordinate, on shores of widths n₁,…,nᵣ. Recover the full observable array, not a chosen presentation by faces. Put s=min nᵢ≥2 and D=∏ᵢ(1−1/nᵢ). Norms are unweighted Euclidean norms on arrays.

**Exact worst-case bound.** After 1≤t<s specified cell erasures, the greatest possible least-squares amplification of additive noise on the retained entries is
```
sqrt((s−1)/(D(s−t))).
```
It is attained by erasing any t cells of one line in a smallest shore direction. When s≥3 and t≥2, these are the only maximizing erasure geometries. At t=s there is a non-injective erasure pattern: erase a full shortest line. The sharp binary second-weight gap does not by itself give this real condition number.

## Projection computation

Let Qᵢ=I−J/nᵢ be centering along shore i. The full interaction complement is the tensor product of the mean-zero subspaces. Indeed a face array is constant in at least one coordinate, and the orthogonal tensor decomposition by constant versus mean-zero factors includes exactly all such summands in the face span V. Hence its orthogonal projection is P=I−Q, where Q=⊗ᵢ Qᵢ.

Let E index the erased cells and let R restrict V to retained cells. The square of its least singular value is 1 minus the square of the norm of restriction of V to E: use the Pythagorean identity on each unit array in V. The product of the erased restriction with its adjoint is P[E,E]. Therefore
```
σ_min(R)² = 1−λ_max(P[E,E]) = λ_min(Q[E,E]).
```
This formula applies even when the right side is zero.

Each diagonal of Q is D. A distinct-cell entry is
```
Q[x,y] = D · ∏_(i : xᵢ≠yᵢ) (−1/(nᵢ−1)).
```
Thus every off-diagonal magnitude is at most D/(s−1). The row-sum bound gives λ_min at least D−(t−1)D/(s−1). On t cells of a shortest line all off-diagonals equal −D/(s−1), so the constant vector attains equality. To have equality for t≥2, take a nonzero minimizing unit vector. In the quadratic-form bound, equality in the sum of absolute coordinate products requires all magnitudes equal and nonzero, and equality in the entry bound requires every pair of erased cells to differ in exactly one coordinate of smallest width when s≥3. Any set with that property lies on a single line: two distinct moves from one pivot in different coordinates produce a pair differing twice. Hence the erasure geometry is uniquely specified up to the choices of line and t positions.

For equal n and three shores, D=(1−1/n)^3. Erasing n−1 cells of one line makes the real inverse amplify by sqrt(n−1)/(1−1/n)^(3/2), even though the retained last cell still certifies the line in the noiseless code. This quantifies the difference between the combinatorial distance and the real noise budget. The same comparison at a [cyclic reflection seam](https://github.com/eliottcassidy2000/math/blob/bed157ef3b97409a6dca462780d4b9e60e3dc6d5/research/weil-bsd-cyclic-reflection-seam-exact-spectrum-stability.md) was governed by a Fourier mode; here it is governed by collinear erasures. The [Paley trace row erasure theorem](https://github.com/eliottcassidy2000/math/blob/19121b25b78d3273e07dcd012cac430e89f2b7d5/research/weil-paley-elliptic-three-erased-trace-rows-and-odd-unicycles.md) likewise depends on which erasures share a marked geometric carrier, but uses different equations. This box calculation is a finite real-noise bound, not a statement on elliptic rank or a uniform prime-gap estimate.

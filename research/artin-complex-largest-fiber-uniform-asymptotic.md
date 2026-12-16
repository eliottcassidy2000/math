# Maximum complex trace fibers: a universal uniform profile and a coatom constant

This is a complex analogue of the [rational largest-fiber polytope](https://github.com/eliottcassidy2000/absolute-shtuka/blob/df9992300e31e8e43dd1522abb739768b0ab9c54/sources/artin-rational-coatom-largest-fiber-convex-body-asymptotic.md). It applies to any fixed set of erased Galois orbits and gives a closed constant when the erasures are coatoms. The rational model does not have the same transitive eigenvalue symmetry and need not obey the same formula.

## Any fixed erasure menu

For order dividing m let U be the real Fourier subspace of eigenvalue-multiplicity differences supported on the erased orbits, with rank trusted. Let L=U∩Z^m. The subspace is rational because the zero conditions are cyclotomic polynomial divisibilities on the multiplicity polynomial; L spans U. Put d=dim U, normalize volume so that L has covolume 1, and define
```
P(b) = {f∈U : b_j+f_j≥0 at all eigenvalue indices j},
P = P(1,1,…,1).
```
Let F(N) be the largest number of complex multiplicity vectors of rank N with the same surviving trace word. For any nonempty erasure menu,
```
F(N) = Vol_L(P) (N/m)^d + O_m(N^(d−1)),
```
where the error may be taken uniform in the finitely many menus at fixed m. Also, the convex hulls of any maximizing fibers, divided by N/m and centered at their intrinsic centroids, converge to P centered at its centroid.

**Proof.** Given a nonnegative integral representative b of rank N, its fiber is exactly P(b)∩L. The cyclic translation action on eigenvalue coordinates preserves U and L because it only multiplies each Fourier coordinate by a root of unity. It acts transitively on the m inequality labels. Average all translates of P(b) as convex bodies. By linearity of the inequalities the average is contained in (N/m)P; by Brunn–Minkowski its volume is at least that of P(b). This proves the continuous maximum at uniform multiplicities without guessing the normal directions of an optimal body.

For the actual point count, fix a bounded fundamental parallelotope Q for L centered at 0 in U. Its lattice translates have disjoint interiors. Choose c with Q⊂cP. The lattice point count in P(b) is at most Vol_L(P(b)+Q), bounded by the same symmetrization at budget N+mc. For a lower bound put k=floor(N/m) copies at each eigenvalue. All points of kP∩L give distinct representations; common padding gives exact rank N. Since the fundamental tiles covering (k−c)P are centered at points of kP, their count is at least Vol_L((k−c)P). This gives the error bound. For stability all scaled P(b) are uniformly bounded (every f_j≥−N and Σf_j=0). A limit of normalized maximizing bodies has maximal volume, by the parallelotope comparison and continuity of volume. Equality in the Brunn–Minkowski averaging makes every translate of the limiting body a geometric translate of it (the volumes are equal); their average must be P because it is contained in P and has the same volume. Centering removes the remaining translation. The same proof applies to the fiber hull via its Q-thickening.

## Coatom specialization

Erase power traces at m/p for primes p in a nonempty S. Set D=Σ_(p∈S)(p−1). By the [coatom Fourier decomposition and integrality](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3a19a06c63fef2e0903bb7d44ee455a9a5efd100/sources/artin-rational-coatom-erasure-rigidity-and-prime-pair-collisions.md#complex-version-the-largest-erased-prime-wins), the difference has a unique form f(j)=Σ_p a_p(j mod p), where each a_p is an integer zero-sum p-tuple. Explicitly, comparing two j's differing in just the p-coordinate gives all within-tuple differences integral, hence each average-zero entry has denominator dividing p. Pairwise coprimality and integrality of f force each entry integral. Thus this is an isomorphism of lattices, of dimension D rather than |S|.

Define t_p=−min a_p ≥0. Since CRT allows all minima to be taken simultaneously, P in these coordinates is simply Σ_p t_p≤1. In the first p−1 free coordinates the region t_p≤z is a simplex of side parameter pz: translate each entry by z and the p nonnegative entries sum to pz. Its normalized lattice volume is (pz)^(p−1)/(p−1)!. Convolution of these monomial volume laws (or the elementary simplex beta integral) gives
```
F(N) = [∏_{p∈S} p^(p−1)]/D! · (N/m)^D + O_m(N^(D−1)).
```
For m=6 and both coatoms erased this is N³/72+O(N²); the rational largest fiber instead has leading order N²/24. For one erased prime the exact largest fiber is binomial(floor(Np/m)+p−1,p−1). Indeed any baseline gives p lower bounds on its zero-sum tuple by taking the minimum in each residue class, and their sum is at most floor(Np/m). Equality comes from realizing every lower bound uniformly inside its class and padding the leftover rank.

## Uniform baseline: exact finite spectrum

With k copies of each eigenvalue, the coatom fiber count is exactly the coefficient of x^k in
```
(1−x)^(-1) ∏_{p∈S} [ (1−x) Σ_{t≥0} binomial(pt+p−1,p−1) x^t ].
```
Each bracket counts tuples at their *exact* t_p. Its numerator over (1−x)^(p−1) is a polynomial, so this gives an eventual polynomial of degree D, and the leading constant above. At m=6 the uniform rank-6k fiber has exactly 3k³+(9/2)k²+(7/2)k+1 candidates (1, 12, 50, 133 at k=0,1,2,3). The uniform profile is established as the asymptotic optimizer, not asserted to maximize the finite count for several erased primes.

This is local information about finite complex Frobenius factors, not a statement of global compatibility or a construction of a shtuka.

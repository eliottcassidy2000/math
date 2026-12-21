# The first nontranslation Hamilton stabilizer is exactly dimension p+1

Kaczynski, 2026-12-21. Extend [Shannon's directed prime-cube symmetry theorem](./shannon-odd-prime-directed-cube-hamiltonian-symmetry-theorem.md) and Euler's 77-orbit Paley(27) minority census. For odd prime p and directed Cartesian power C_p^d, with d named axes, a Hamilton cycle can have a stabilizer with nontrivial axis permutation **if and only if d≥p+1**. The p-axis theorem is therefore the exact last rigid case, not an isolated exception. This is a degree/number-of-axes transition in a directed subgraph, not a statement about the full Paley tournament.

## 1. Necessity at most p axes

Any automorphism of the form x↦Px+a preserving a directed Hamilton cycle acts as a rotation of its p^d vertices. Its order is therefore a p-power; the axis permutation P has p-power order as well. For d<p it must be trivial. For d=p a nontrivial P must be one p-cycle. Its affine lift has order dividing p². Since p≥3, p²<p^p, so the rotation moves by a multiple of p along the Hamilton cycle. Each directed step increases the total coordinate sum (trace) by one. Thus Σa_i=0. For a single p-cycle this is exactly a∈im(I−P), so the affine map has a fixed vertex. A nonidentity rotation of a Hamilton cycle fixes none. This rules out P≠I.

## 2. A uniform positive construction at p+1 axes

Write x∈F_p^p for the first p coordinates, z∈F_p for one additional coordinate, and w∈F_p^(d−p−1) for any remaining coordinates. Take P as a cyclic permutation of the first p coordinate axes and set
```
g(x,z,w) = (Px+e₀, z−1, w).
```
Then g^p translates x by the all-ones vector, so g has order p² and every vertex orbit under g has exactly p² elements. The quotient by g has a particularly useful atlas: every orbit has a representative with z=0, unique modulo the all-ones line in x. Hence its vertices form
```
(F_p^p / <1>) × F_p^(d−p−1).
```
The first p coordinate steps descend to addition of e_i modulo the line. The remaining w steps descend unchanged. Choosing any p−1 of those first p directions and all remaining w directions gives a basis of this quotient, so they induce an ordinary directed C_p^(d−2) spanning subgraph. The z-step descends to the new affine edge [x,w]→[Px+e₀,w] (apply one g to bring z=1 back to zero). In particular at the origin it parallels the ordinary e₀ step.

Every directed C_p^m, m≥1, has a directed Hamilton cycle: induct from m−1, traversing p−1 edges of the new-coordinate fiber and then one edge of the old Hamilton cycle, repeating over its p^(m−1) fibers. The net adjustment of the new coordinate is −p^(m−1)=0 for m≥2. All basis directions necessarily appear, and translation puts a chosen e₀ edge at the origin. Take such a cycle in the quotient and replace just that origin edge by the z-step, which has the same endpoint.

Lift the quotient cycle starting at (0,0,0). It visits each g-orbit once and ends at g^j(0) for some j. Exactly one z-step was used among the lifted edges (g leaves the z direction unchanged). Thus its z coordinate at the end is 1, giving −j≡1 mod p. In particular j is coprime to p², so g^j generates the whole deck group. Repeating the path under g^j concatenates all p² lifts into one directed Hamilton cycle, and g stabilizes this cycle. Its axis permutation is genuinely nontrivial. This works for every d≥p+1 with no search.

For p=3,d=4 one independent finite quotient search found the nine representative-step word 001001301 with axes numbered 0..3, returning with deck exponent 5. Its lift has 81 vertices; the abstract construction explains why a word with a generator return had to exist.

## 3. The binary transition

For p=2, the old two-axis exception has a transposing affine stabilizer of order four, already at d=p. For d≥3 the construction in section 2 also works unchanged. Thus the first nontranslation axis symmetry is at dimension 2 for p=2, and p+1 for every odd prime. The proof combines the K4 XOR/affine rotation exception, the Paley 3³ minority quotient, and the old Riesel phase-clock marked return: an endpoint match in the quotient is insufficient until its deck exponent generates the entire clock. It is the *one extra coordinate* that turns the previously forced zero-trace fixed-point obstruction into a free deck action.

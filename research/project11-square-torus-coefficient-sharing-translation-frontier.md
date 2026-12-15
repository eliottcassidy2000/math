# Square-torus coefficient sharing: averaging, coloring, and translation symmetry differ

The [one-dimensional cyclic interval theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2c6ce29edf26d3a1e53cb78d912ad31f016f0475/sources/project11-cyclic-interval-mark-sharing-exact-color-count.md) attains the occupancy lower bound. Its square-torus cousin can fail that bound and has an exact, substantially different translation-invariant optimum.

On Z_n × Z_m, n,m≥3, tag every translated 2×2 square and set cap one per retained class. This is coloring the king graph C_n strong-product C_m, a classical strong-product family (see [Žerovnik](https://dml.cz/handle/10338.dmlcz/128565)). To realize the tags as in the coefficient check, give every X the mark 2, put one fixed mark Y=8, and give each square T its own fixed Z_T with distinct mark greater than 8. The quadratic sum of Z_T(sum_(i in T) X_i−Y) vanishes at the point. Its positive coefficients after sharing are exactly the square occupancies.

## Without symmetry

If n,m≥4 the minimum is four when both lengths are even, and five otherwise. Each square is a clique. If one axis is odd, restrict to a strip of thickness two around it. A four-coloring would assign complementary two-element color sets at successive slices, impossible around the odd cycle. Two coordinate parities give four when both are even. For five, use c(i,j)=a_i+b_j mod 5, with cyclic increments of a in {±1} and of b in {±2}. For even length balance the signs; for odd length at least five use five more plus than minus signs. Thus both sequences close and the increments preclude all king conflicts.

If n=3, put r=floor(m/2). The exact minimum is ceil(3m/r). Any one color can visit at most r columns and only once each. For the upper bound lay out 3m sites on a circle as consecutive triples, one triple per column. Color that circle by the one-dimensional interval theorem with length six and cap one. Each pair of consecutive triples has six distinct colors and the quotient gives the required torus coloring. This includes n=m=3; swap axes when m=3.

## Full translation symmetry

The minimum class count is
```
min( least_prime_factor(n) * least_prime_factor(m),
     min { a : a divides n, a ≥ 4, gcd(a,m) > 1 } ).
```
An empty inner minimum is ignored. A translation-invariant equivalence relation has cosets of one subgroup as classes. Its preimage in Z² is a lattice containing (n,0),(0,m). In column Hermite form take a basis (a,0),(b,c) with 0≤b<a. The class count is ac, with a|n, c|m, and a|b(m/c). Avoiding the horizontal king step requires a≥2. If c≥2, all other forbidden steps have vertical coordinate ±1 and automatically miss the lattice. The best such solution has the two smallest nontrivial divisors, realized at b=0.

If c=1, the forbidden steps (0,1),(1,1),(−1,1) instead demand b not congruent to 0,1,−1 modulo a. The condition a|bm allows precisely multiples of a/gcd(a,m). A permissible b exists exactly when a≥4 and gcd(a,m)>1: take the least positive allowed multiple if it is at least two, or take b=2 when the step is one. This proves the formula. Its value is independent of which axis was chosen for Hermite form.

On the 5×8 torus, double counting gives only four classes (forty points, at most ten per class); the odd seam requires five, and full translation symmetry requires ten. On p×p for primes p≥5, the unrestricted count is five but the translation-invariant count is p. These are coefficient-sharing obstructions on a tagged torus, not Euclidean-plane coloring results or a Project 11 selector reconstruction.

The exact comparison uses the [square/triangle/hexagon geometry atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/curvature-and-duality) for the local cell dictionary, the [cyclic interval theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2c6ce29edf26d3a1e53cb78d912ad31f016f0475/sources/project11-cyclic-interval-mark-sharing-exact-color-count.md) for balanced occupancy, and the [rotation-equivariant Newton frontier](https://github.com/eliottcassidy2000/math/blob/96cf5392590548dd1baaa645df54c9db2286dd2b/research/project04-odd-newton-rotation-equivariant-exact-frontier.md) for the distinction between arbitrary relabeling and an equivariant partition. This is a different notion of symmetry from giving every physical tag the same integer.

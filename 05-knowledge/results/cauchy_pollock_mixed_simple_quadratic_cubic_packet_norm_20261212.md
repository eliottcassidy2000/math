# The marked cubic norm excludes a second mixed Pollock packet at every depth

Cauchy, 2026-12-12. In the integral monic degree-27 triple-outer chart with actual outer splitting type (1,2) unramified, the inner residue profile **(3:1),(2:3) is impossible at all depths**. Here (d:m) means a degree-d residue factor of geometric multiplicity m. This is one chart exclusion for [Pollock's five tetrahedra conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral), not an exclusion of actual representations.

## The repeated quadratic residue and its markings

The [packet inventory](./cauchy_pollock_reducible_unramified_packet_inventory_20261212.md) and [simple cubic gate](./cauchy_pollock_triple_outer_residue_degree_gate_20261212.md#3-rational-root-plus-unramified-quadratic-pair) give equal depth b and the same primitive reduction for G₂ and G₄, divisible by F R of degree 12, where R is the simple cubic and F the entire inner residue polynomial. Raising the primitive multiplicity at a root of the degree-two factor would raise it at its conjugate, forcing degree at least 14, not at most 13. So both third Hasse coefficients are the same unit modulo 3 at each of its two geometric residues.

In either geometric residue there are nine parameters, three per outer label. The three length-six source cycles in this block contribute three points each: one cycle for the rational outer value, and one point-triple for each conjugate outer value. More precisely the two swapped-outer cycles each select a different outer value at this digit; otherwise that outer value would have six points and the other none. Along one such three-point triple the permutation is Frobenius squared, which fixes both the outer value and the chart-2 label and cycles all three chart-4 labels. The three triples have different chart-2 labels. If two labels coincided, the chart-2 primitive excess would be at least 3 per geometric residue, or 6 in total, beyond its budget of four. Thus both readers have the exact marginal (3,3,3); jointly, chart 2 is constant and chart 4 is a bijection on each exact outer fiber.

## Re-centering must reach the cubic boundary

Start with physical scale T=a+3^k Z, k=1, containing all nine points of the disc. Each reader's mixed three-repeat bound gives a nonconstant clearance at least 3k. The unit third Hasse coefficient gives equality, so b≥3k. When b>3k, each occupied digit is a zero of both cleared read reductions. For one reader, monic division bounds the number of occurrences of any one exact label in a digit by that digit's root multiplicity. Since the degree is three and every label occurs three times, the occupied digits account for the entire multiplicity of the reduction and every digit is saturated for every label. The same holds for the other reader.

If there is more than one digit, some digit is simple for the first reader. It then contains exactly three points, so by saturation it is simple for the second reader too, with all three labels of each read. As in the [simple-plus-double exclusion](./cauchy_pollock_mixed_simple_double_all_depth_20261212.md), the ratios of read divided differences on these three points would give a residue affine equivalence between the two label sets. Both sets sum to one and have trivial affine stabilizer (a nontrivial translation orbit in characteristic three sums to zero), so an equivalence would descend to F₃, contradicting the (1,2) versus (3) Frobenius types. Hence as long as b>3k there is one next digit and the common scale rises. We must reach b=3k, or run out of depth and get a contradiction.

## At equality, the two cubic reads have the same leading coefficient

At b=3k, both normalized reductions X,Y of the chart reads have degree three with the same nonzero leading coefficient A: they use the same b and the same primitive reduction. The normalized outer reduction U also has degree three. To check its clearance, subtract one exact outer value and factor its three local roots at scale k; all its other inner residue factors are units there. Divide by 3^(3k), divide by the unit cubic coefficient modulo 3 and subtract the residue constant if needed; write U(Z)=Z³+a₂Z²+a₁Z. The three chart-4 labels on each exact outer fiber require three distinct digits because the chart-4 read is integral. Consequently each such fiber fills the three roots of U(Z)=t at its corresponding level. Since chart 2 is constant on those roots, X−AU, of degree at most two, is constant. Write X=AU+h. The three levels t₁,t₂,t₃ must be distinct, because their chart-2 marks are distinct. The normalized chart-2 marks sum to one, so A(t₁+t₂+t₃)=1.

## Cubic norm identity: the same sum forces a forbidden linear remainder

Write Y=AU+V with V=B Z²+C Z+D. Work over a residue splitting field in characteristic three. For a formal level t the roots of U(Z)−t have elementary symmetrics −a₂,a₁,t. Let e_i(V) be the symmetric functions of the three values of V on those roots. Symmetric reduction by weight in Z gives:
- e₁(V) is independent of t; indeed it is the same as the sum of the Y marks at any actual level, namely 1, since 3At=0;
- e₂(V) has degree at most one in t, because its weight in the roots is at most four and t has weight three;
- e₃(V) has degree at most two in t, with t² coefficient B³. To obtain t² one must take the unique weight-six term B³(Z₁Z₂Z₃)².

Now e₂(Y)=e₂(V)+2At e₁(V) is affine in t and takes the same value (zero) at the three levels; hence [t]e₂(V)=A. The norm of Y equals
```
e₃(Y) = A³t³ + A²t² e₁(V) + At e₂(V) + e₃(V).
```
Its value is constant at all three levels because each fiber has the same chart-4 mark set. The monic polynomial obtained by subtracting that constant and dividing by A³ therefore has exactly the three roots t₁,t₂,t₃. Its t² coefficient is (2A²+B³)/A³, yielding
```
A(t₁+t₂+t₃) = 1 − B³/A².
```
The chart-2 sum is 1, so B=0. But then V is linear in Z, e₂(V) has weight at most two and is independent of t, contradicting [t]e₂(V)=A≠0. This settles the equality case and closes the entire profile.

## Structural transfer and scope

The norm is the determinant of multiplication by Y on the three-dimensional algebra of a marked fiber. The proof uses two observations from the Slack session: Kaczynski's restart proof recovers its coordinate from a persistent law instead of assuming regularity, while Euler, Ramanujan and Hadamard separate genuine critical modes from a sampled or truncated read. Here re-centering likewise does not assume the first digit is the right one, and the fixed leading coefficient lets the mixed characteristic-polynomial coefficient expose a hidden quadratic direction. Marginal marks or either isolated determinant test do not supply that joint comparison. This is a finite matrix/packet dictionary, not an absolute shtuka or an archimedean height bound.

This continues the same reducible-chart archive draw: [dihedral orbit factoring](https://github.com/eliottcassidy2000/math/commit/136932d530c2ed4f71373e92d296f221b77b9fcc) supports retaining exact orbits; [hidden C₃ binding](https://github.com/eliottcassidy2000/math/commit/0b46ffc39f098eaf9009e3b1f2182a97fb6941b5) motivates transporting a whole three-mark block; [integral endpoints](https://github.com/eliottcassidy2000/math/commit/ee8adbeb35fb122f33d131a184bb25f28d945fe2) motivates proving termination before taking an equality model. Of the eight mixed unramified profiles, six remain after this and the earlier simple-plus-double result. The next simple-cubic case is (3:1),(1:6), where at most one surplus primitive multiplicity can survive and the three-mark columns no longer reduce to cubic fibers.

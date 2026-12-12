# Integral trace gluing for arbitrary heat orbit count

The [three-orbit Eisenstein minimum](three_orbit_heat_imbalance_eisenstein_exact_minimum.md) and [four-orbit Gaussian parity rule](four_orbit_heat_imbalance_closed_gaussian_generators.md) are instances of one integral Fourier lattice. This gives an exact finite membership and index description at every orbit count; it does not claim closed shortest-vector formulas at higher counts.

Let the signed doubling quotient at a prime conductor p have size m, and order its coordinates cyclically. For an integer orbit vector v=(v_j) of sum zero, put F_d=Σ_j v_j ζ_d^j for each d|m, taking F_1=0. Conversely a tuple F_d∈Z[ζ_d] for d>1 comes from a unique integral sum-zero vector precisely when
```
Σ_(d|m,d>1) Tr_(Q(ζ_d)/Q)(F_d ζ_d^(−j)) ≡ 0 mod m
for every j mod m.
```
These are the complete cross-character gluing conditions. Indeed grouping ordinary DFT inversion by the exact order of the frequency gives the inverse coordinates as exactly the displayed integers divided by m; forward inversion recovers the prescribed tuple. Orthogonality also gives
```
Σ_j v_j² = (1/m) Σ_(d|m,d>1) Tr(F_d conjugate(F_d)).
```
Thus the Euclidean shape separates over the cyclotomic components, but the exact integral lattice does not.

The index of this trace-glued sublattice in the product of the cyclotomic integer rings for d>1 is
```
sqrt( m^m / ∏_(d|m) |disc Q(ζ_d)| ).
```
For the full group ring Z[X]/(X^m−1), its discriminant has absolute value m^m, obtained from the product of the derivatives of X^m−1 at its roots. The product of integer rings has the product of their discriminants, giving the square of the index. Projecting onto the d=1 coordinate is surjective for both lattices (the vector e_0 has F_1=1); hence the same index holds when restricting to the augmentation kernel F_1=0, by taking quotients of the two exact sequences.

Now p is coprime to m and all m-th roots lie in Z_p. [Gauss's physical moment theorem](https://github.com/eliottcassidy2000/math/blob/a526394e96f229ff6ad87d93e9d0c41fdc611471/05-knowledge/results/exact_physical_heat_moment_character_lift_20261212.md) says that the conjugate evaluations at these roots must lie in p-power ideals specified character by character, and that this condition is sufficient after imposing integer orbit coordinates. Therefore the p-adic moment conditions and the trace congruences at primes dividing m impose independent index factors. In the whole product of integer rings the exact physical moment-lift lattice has index the displayed trace index times p^(sum of the nonconstant character exponents). For m=3 the trace index is 3, giving the Eisenstein augmentation ideal; for m=4 it is 8, accounting for the real/Gaussian parity reconstruction before any p-adic restrictions. This is an integral-gluing mechanism, not a claim about absolute shtukas or an upper bound on efficient physical lifting.

# Composite odd kernels: only prime-power conductors carry finite Schur bits

Let G=C_m⋊C_(2^k), with m odd and k≥2, and inversion by the complement generator b. Let A be the maximal scalar Frobenius order, C the rational-valued complex character lattice, and R the lattice from representations over Q. Then A=C and
```
A/R ≅ (Z/2)^B,
B=τ(m)−1 + Σ_(p^a || m) a·max(0,k−ν_p),
ν_p=v₂(p−1) for p≡1 mod 4, and ν_p=1+v₂(p+1) otherwise.
```
Each nontrivial odd conductor e|m gives one real bit. The finite-place bits occur **only** at prime-power odd conductors e=p^i, and there they obey the [prime-kernel cutoff](https://github.com/eliottcassidy2000/math/blob/ed2aad71466e31b9c7cc421dd2121a771c797615/research/scalar-metacyclic-inversion-power-two-complement-schur-spectrum.md). In particular a mixed conductor, for example 15, contributes the real bit but no finite bit, even when both of its prime-power restrictions have finite obstructions.

## Marked saturation

The inside subgroup H=<a,b²> is cyclic of order m·2^(k−1), with its full divisor grid. All outside elements conjugate by the odd kernel to odd powers of b, hence give one extra rational mark. Its square lies at the top of the pure 2-power chain. Thus the [incoming-depth conditions](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb182053261532784e83239247e9d287ce6e8177/notes/project-zeros-scalar-frobenius-incoming-depth-maximal-order.md) are the cyclic conditions on H, with one extra 2-digit along each pure 2-power edge, plus the new leaf congruence. This is equivalently the fiber product of the cyclic maximal orders on H and <b>, over their common subgroup <b²>.

For each e>1 dividing m and 0≤j<k, the degree-two irreducibles induced from H with odd conductor e and b²-parameter of order 2^j form one rational Galois orbit. Its sum restricts to the full primitive conductor e·2^j row of H's cyclic basis and vanishes on the outside mark. On <b> this row is an integral rational-valued cyclic character, thus a virtual rational cyclic character. Take any scalar tuple in A and use those orbit sums to remove all e>1 coefficients from its restriction to H. The remaining restriction is independent of the odd coordinate. Its values and the outside value are now all supplied by its restriction on <b>, where cyclic saturation applies. Inflation from G→<b> fills them without changing the odd-independent profile. This proves A=C.

## The local norm at a mixed conductor

For e>1 the character field is K=Q(ζ_e+ζ_e^−1,ζ_(2^j)), with quadratic extension L=Q(ζ_e,ζ_(2^j)); its involution is inversion on ζ_e and fixes ζ_(2^j). As in the prime case the cyclic algebra has parameter ζ_(2^j) (compare [Benson](https://link.springer.com/article/10.1007/s00013-023-01963-x)). The j=0 block splits. For j=1 the real norm forbids −1. For j≥2 the base has no real place and the parameter is a unit.

At a finite rational prime p, cyclotomic inertia is trivial on roots of unity of order prime to p. If e has at least two distinct prime factors, inversion on ζ_e acts nontrivially on such an odd prime-to-p root, whichever p is chosen. Therefore this involution is not in inertia at any finite prime of L/Q. Relative inertia of L/K is the intersection with its order-two Galois group, so L/K is unramified or split at every finite place. Its unit parameter is a local norm everywhere; the cyclic Hasse norm theorem splits the algebra. This does not follow by treating the prime-power components as separate Schur tests: it uses the single common involution.

If e=p^i, the quadratic extension is ramified above p, with the same residue field p^ord_(2^j)(p) as in the prime-kernel calculation. Reduction tests whether the primitive 2^j-th root is a square there; hence exactly the same cutoff ν_p, for each i=1,…,a. No extra obstruction occurs away from p. Each nonsplit algebra has index two, and these impose independent coefficient parities on distinct Galois orbits of irreducibles. Summing the exact orbit losses gives B, with no preceding scalar discrepancy. This is a statement about representation descent on scalar marks, not an arithmetic projective lift.

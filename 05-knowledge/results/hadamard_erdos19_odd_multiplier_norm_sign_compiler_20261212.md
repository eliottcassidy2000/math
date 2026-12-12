# An odd multiplier group can be imposed on the antipodal signs

The [frozen-mark theorem](./hadamard_erdos19_constant_weight_lift_code_frozen_marks_20261212.md) gives necessary orbit constraints. There is also an exact symmetry reduction for any odd-order group of affine automorphisms of the unsigned block: a lift exists iff an orbit-constant lift exists. This is stronger than checking a signed sum of orbit sizes.

Let D be a cyclic biplane block in an odd quotient. Write pair-of-differences constraints multiplicatively as products of four signs equal to −1, cancelling repeated appearances of a mark. Every affine automorphism of D permutes these equations: equal quotient distances are transported to equal quotient distances, and the sign equations in the odd-clock CRT splitting need no carry. For a sign lift s and any odd-order subgroup Γ, put
```
s^Γ(x) = product_(γ in Γ) s(γx).
```
Each constraint for s^Γ is a product of |Γ| valid constraints, so its right side is still −1. The signs are literally constant on Γ-orbits. Equivalently on each mark orbit the new sign is the product of the old orbit signs (each sign appears |Stab(x)| times, an odd number). This is a constructive projection; it is the identity on orbit-constant signs.

It preserves the choice of normalized total on the square rail, since the product of all signs remains unchanged and this parity distinguishes the two possible totals ±√r. Thus solve the exact XOR system on one variable per orbit, optionally including the one normalization equation. In coordinates, replace each equation's mark multiset by its parity multiplicities on the orbits. A surviving normalized solution transports back to an actual lift without any further compatibility check. No sufficiency is claimed for the weaker integer orbit-size sum test.

## Why the prime clock loses no affine symmetry

On an odd prime quotient an affine group stabilizing D has no nontrivial translation, since a translation is transitive and D is proper. It injects into the cyclic unit group. If its order were even it would contain an involution, necessarily an affine reflection. But no odd-clock λ=2 block can be reflection invariant: for an opposite nonzero pair y,−y after recentering, the reversing involution on the two ordered pairs representing 2y has precisely one fixed representative. It cannot act on a two-element set with exactly one fixed element. Thus the entire affine stabilizer on a prime quotient has odd order, and our reduction uses all its orbits, not an arbitrary subgroup.

This gives another short proof of the transitive-multiplier obstruction: after the projection, a transitive group forces all signs equal, contradicting the required normalized total. For composite clocks the same projection applies to the odd part of any stabilizer; it does not assume away genuine even-order transports.

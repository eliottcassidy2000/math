# Two barriers for directly indecomposable reverse rays

The [Mathieu reverse ray](hadamard-aut-tower-fixed-terminal-nonabelian-reverse-ray.md) gives arbitrarily long ordinary Aut timers, but its complete factor is inert. There are two exact restrictions on modifications that try to couple the countdown to a nonabelian core.

## A complete normal subgroup cannot be coupled by an extension

If C is a complete normal subgroup of G (centerless and every automorphism inner), then G=C×C_G(C). In fact each g acts on C by conjugation by some c in C, so c⁻¹g belongs to the centralizer; their intersection is Z(C)=1. This applies even when C was not assumed characteristic. If C is characteristic, so is its centralizer, and Aut(G)=Aut(C)×Aut(C_G(C)). In particular replacing the Mathieu direct product by a nonsplit extension with the *same normal Mathieu core* cannot produce a directly indecomposable clock. A useful variant must change the core, abandon its normality, or allow it to participate in the transitions.

## Coupling the odd cyclic register by inversion makes the clock stop in one step

For odd n≥3 let A=C_n. The inversion extension Dih(A)=A⋊C₂ is directly indecomposable, but its exact ordinary tower is
```
Dih(C_n) → Hol(C_n) → Hol(C_n) → …
```
with canonical stabilization at the first Hol stage (already at the seed for n=3). For the dihedral group A is the derived subgroup, since inversion has displacement −2, an automorphism of A. An automorphism sends a generator of A to any other generator and the reflection to any reflection, giving the holomorph H=A⋊(Z/n)^×.

In H the derived subgroup is again A: the quotient is abelian and inversion again produces all of A as commutators. Any automorphism of H acts by a scalar unit u on A. Since the quotient acts faithfully on A and these scalars commute, the induced action on the quotient is the identity. After removing conjugation by (0,u), the remaining automorphism is identity on A and has the form (0,v)↦(d(v),v), where d(vw)=d(v)+v d(w). Evaluate on the commuting pair v and −1:
```
2 d(v) = (1−v) d(−1).
```
Because n is odd, d(v)=(1−v)c for c=d(−1)/2, exactly conjugation by translation c. The center is trivial: centrality against A forces scalar one, and then commuting with inversion forces the translation zero. Thus H is complete.

For direct indecomposability of Dih(A), a direct product would split its quotient by the derived subgroup A, of order two, so one factor would lie in A. It would be centralized by a reflection in the other factor, forcing triviality. We do not assert the same about H for composite n.

Thus the simplest noncentral coupling of the cyclic countdown erases the timer rather than internalizing the increment. These are no-go tests for specific families, not a decidability or halting reduction.

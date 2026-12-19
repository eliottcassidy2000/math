# A stronger Frattini power test for the cyclic shear-source exception

In the [cyclic-source exception](https://github.com/eliottcassidy2000/math/blob/7dcb0e5a2ec1f36265a8192a2ef9e7ee64ff1df0/research/automorphism-loop-abelian-phase-shear-source-must-be-cyclic.md), the abelian output forces a stronger constraint than Ω_b(Z(P))⊆Φ(P). Its image in the abelianization lies in the subgroup of 2^j-th powers, where 2^j is the exponent of Z(P)∩Φ(P).

## A characteristic central action visible inside the split output

At an abelian output all automorphisms of P centralize the Hom factor, hence fix Ω_b(Z(P)) pointwise. In particular every element (u) of the central-involution subgroup is fixed. All automorphisms also act trivially on P/Z(P), by centralizing Inn(P).

Write (Z=Z(P)), (E=P/\Phi(P)), and let (S=\Omega_1(Z)\). As noted in the [rank-six proof](https://github.com/eliottcassidy2000/math/blob/45f86e3b00d3ca12cd6244981e468bdccf1a7c54/research/automorphism-loop-abelian-phase-rank-six.md), S is contained in Φ(P). For each homomorphism from P to S the map (x\mapsto x f(x)) is an automorphism: f kills Φ(P) and therefore kills its own outputs. These particular automorphisms have order at most two. To obtain higher-order witnesses, use the analogous power automorphisms on the center only when a lift exists. The following observation gives a lift that does not depend on choosing a complement to Z.

If a cyclic central coordinate has order 2^a and (c=P_{\rm ab}) contains a cyclic factor of order at least 2^j with j≤a, homomorphisms to that coordinate give automorphisms whenever their entire image is inside Φ(P). Indeed the induced action on P/Φ(P) is the identity, so the endomorphism is surjective by the Frattini criterion. For this endomorphism to fix Ω_b(Z) it is necessary that every such homomorphism vanish there. In particular take the subgroup (Z\cap\Phi(P)). Any otherwise possible shear restricts to zero on Ω_b(Z), since the abelian output forces central fixation. This gives the precise subgroup test
```
image of Ω_b(Z) in P_ab ⊆ 2^j P_ab,
j=log2 exp(Z∩Φ(P)).
```
Indeed maps P_ab→C_(2^j) separate the quotient by 2^j P_ab, and embed that target in Z∩Φ(P). This obstruction is stronger than the previous inclusion Ω_b(Z)⊆Φ(P) whenever j≥2 and the image of Φ(P) in P_ab is not already contained in 2^j P_ab. It does not, by itself, force a strict center-exponent bound or settle the cyclic case.

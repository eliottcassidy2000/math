# Two unequal higher dyadic registers cannot return in two Aut steps

Let A be any finite abelian group with two direct summands C_(2^a) and C_(2^b), with 2≤a<b. Put G=Aut(A). Then G/Z(G) is nonabelian, so Aut(G) is not abelian. In particular the remaining [distinct-exponent entrances](automorphism-tower-distinct-exponent-primary-first-step-no-increment.md) with two higher factors cannot give an abelian return with slowdown two.

On these summands write
```
F(x,y)=(x+y,y),
H(x,y)=(x,y+2^(b−a)x),
D(x,y)=(−x,y).
```
The first coordinate is reduced modulo 2^a, the second modulo 2^b. Extend each map by the identity on the other factors. D conjugates H to H⁻¹, so their commutator is H² or H⁻², depending on convention. This commutator is not central because H² and F do not commute. At (0,1), F H² gives (1,1), whereas H² F gives (1,1+2^(b−a+1)), different since a≥2. Thus the derived subgroup of G is not contained in its center. The conjugation map embeds G/Z(G) into Aut(G); its nonabelianness excludes a return there.

For a seed with noncyclic 2-primary part and all exponents distinct, this and the [C₂ × C_(2^m) calculation](euler-tower-dyadic-two-register-no-abelian-return.md) exclude every two-step abelian return if the 2-primary part has exactly two factors. For three or more distinct exponents there are automatically two higher factors, so the same two-step obstruction applies. A cyclic odd part just gives the direct product of automorphism groups at the first step, preserving the displayed noncentral commutator. The earlier all-depth quaternion argument applies to the stated two-factor dyadic seed, not automatically to all multiregister groups.

This proof does not forbid a later abelian return. Doing that would need a persistence invariant beyond a noncentral commutator, or a structurally different compiler with nonabelian checkpoints.

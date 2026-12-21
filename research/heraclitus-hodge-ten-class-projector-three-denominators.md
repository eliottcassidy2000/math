# The tenth Hodge direction: sharp denominators 7488, 1872 and 936

Work only on [Nemenyi's ruling-preserving Fermat germ](https://github.com/eliottcassidy2000/math/blob/17ff9afb62ecd568fcf325591317c1e80ef561fc/research/nemenyi-hodge-eight-plane-local-quadric-ruling-germ.md). Use [Littlewood's saturated basis and Pham probes](https://github.com/eliottcassidy2000/math/blob/7c2602f3b4744628337b18bbd18991ddb3ecf2a0/research/littlewood-hodge-eight-plane-pham-unit-probes-full-saturation.md). Let Λ be the free unimodular middle lattice, L the span of H and the eight named planes L_s, and M=L+ZA where A is one pulled-back ruling. Let t=8A−36H−S_8 be the primitive orthogonal class, with signed plane sum S_8 having coefficients ±1 and t²=7488. Write P for orthogonal projection onto Qt.

The restriction Λ→Hom(M,Z) is onto: saturation means M is a direct summand of Λ as an abelian group, so homomorphisms extend, and unimodularity represents them by pairings. Consequently the ten pairings at A,H,L_s can be chosen independently as integers. The projection is
```
P(v) = [(8(v,A) − 36(v,H) − Σ_s sign(s)(v,L_s))/7488] t.
```
Thus there are three different exact regimes, where pinning a class means requiring its pairing to be zero:
```
some named plane unpinned         P(image)=Z(t/7488)
all eight planes pinned, H free   P(image)=Z(t/1872)
all nine old classes pinned       P(image)=Z(t/936).
```
In the first line a free plane supplies coefficient 1, even if H and every other plane are pinned. In the second line gcd(8,36)=4. In the third line the numerator is all of 8Z; the untranslated Pham probe already attains 8. These are exact denominators relative to the primitive integral generator t, not bounds obtained by Gram inversion. On restriction to a domain with denominator d in the table, the fraction of residues mod d whose projection has full denominator is φ(d)/d: the resulting coefficient map onto Z/d is surjective.

## The marked-span gluing is of order eight

Inside M, the index of L+Zt is 8, not just the index 2 of using the ruling difference instead of A. This follows from the A-coefficient of t, and L∩Zt=0. Since (A,t)=t²/8, the projection of M onto the line is exactly Z(t/8). The other component of A under the rational orthogonal decomposition is (36H+S_8)/8, in L* because A pairs integrally with L. Its class mod L has order eight because a signed plane coefficient is ±1. The class t/8 in (Zt)*/Zt also has order eight and its discriminant square is 7488/64=117. The L-side representative has square A²−117=243−117=126, consistent with the gluing (their sum is 243). This describes the named Betti lattice and a decomposition on the local algebraic family, not an extension of the tenth class to the pinned endpoint or a Gysin statement in characteristic five.

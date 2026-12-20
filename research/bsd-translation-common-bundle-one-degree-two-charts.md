# A fixed bundle for translated pencils costs one degree, not d

[Euler's translation-covariant pencil](https://github.com/eliottcassidy2000/math/blob/f25a7f930dc86c199709b0829a807a08259f126f/research/euler-bsd-named-sector-translation-covariant-pencil.md) identifies the exact degree-d obstruction and gives a degree-2d repair by putting both pole divisors inside one divisor. If the comparison only needs section pairs in one line bundle, rather than literal inclusion of the original rational functions with both poles, the sharp repair costs **one additional degree** and works for any number of rational translations. There is also a sharp two-extra-degree repair with two charts that preserves the test at *every* point, including the added basepoint.

Let E/Q be a short Weierstrass curve, O its origin, and f a nonconstant rational pencil whose only pole is O, of order d (d=2 or 3 for a nonzero linear pencil). Write g_S=f∘τ_S, τ_S(P)=P+S with S rational, and M_S=O_E(d[−S]). The map g_S is represented by a basepoint-free section pair (u_S,v_S) of M_S. A rational map of degree d represented by any two nonzero sections of a bundle L is obtained from its basepoint-free pair in M_S by multiplying both sections by a common section of L⊗M_S^−1. Indeed, locally cancel the minimum order of their vanishing; the remaining pair is the pullback of O_(P¹)(1), and the cancelled divisor is effective of degree deg L−d. This also proves the minimality statements below.

## One degree for any number of translations

Fix **any** rational line bundle L of degree d+1, with Picard group-law sum Λ∈E(Q). The difference L⊗M_S^−1 has degree one, so its unique nonzero section up to scale has divisor [B_S], where
```
B_S=Λ+[d]S.
```
For example a single fixed bundle O_E((d+1)[O]) has B_S=[d]S as a point. Multiply the two sections by this section b_S. In every good reduction where the pair and the multiplier reduce correctly, the homogeneous finite-field test is
```
(b_S u_S)(b_S v_S)^q − (b_S v_S)(b_S u_S)^q
     = b_S^(q+1) (u_S v_S^q − v_S u_S^q).
```
Away from B_S the multiplier is a unit, hence every jet test and multiplicity is exactly unchanged. At B_S it adds q+1 to vanishing order, so it cannot simply be dropped when that basepoint is marked.

For a finite family of translations and marks, one can avoid rational collisions by choosing Λ outside the finite set of forbidden differences (if E(Q) is infinite). More particularly, a *nonrational* supported point or any of its conjugates cannot coincide with the rational basepoint B_S at all in characteristic zero. The shifted nonrational marks have the same property. For a fixed translated pencil and a finite set of such marks, exclude the finite reduction primes at which a collision or bad model occurs. Thus L=O_E((d+1)[O]) works at all the remaining primes for any fixed finite family, with no claim of one exceptional prime set uniform over all rational S. For a fixed rational mark P, collision is exactly the finite division equation [d]S=P−Λ; for a transported mark P−S, it is [d+1]S=P−Λ.

This one-degree repair is minimal for a family containing S,T with [d](S−T)≠O: if deg L=d no effective base divisor is possible except zero, and L would have to equal both M_S and M_T. It is not the same as putting both original rational functions in H^0(d[O]+d[−S]), which insists on a fixed rational-function gauge and spends d added degrees.

## Two charts recover the unchanged ideal everywhere

If basepoints cannot be excluded, take a fixed L of degree d+2 instead. Every A_S=L⊗M_S^−1 has degree two and is globally generated. Indeed Riemann–Roch on a genus-one curve gives h^0(A_S)=2 and h^0(A_S(−Q))=1 for each geometric point Q. A basis b_1,b_2 over the ground field therefore has no common zero, including after good reduction outside a finite set for a fixed S (or choose a basis directly on the residue curve). Their two multiplied Frobenius tests generate the original test ideal in every local trivialization: one b_i is a unit at each point. This keeps all jets and multiplicities, and the zero scheme, without subtracting a spurious basepoint at any individual read. Degree d+1 cannot achieve this for a fixed S even with many representing pairs, since all multipliers are proportional to the unique degree-one section. Thus d+2 is the sharp degree for a repair by common-bundle charts when every point must be covered.

## Connection to earlier overlap tests

* [Marked-read and common-witness atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md): local agreement requires a unit on the named chart, not just agreement of the zero set after forgetting multiplicity.
* [Mac Lane coherence versus cost in the gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): extra vanishing is a separately tagged local cost. Chart compatibility alone does not erase it; a unit on one chart does.
* [Uniform residue pencil selection](https://github.com/eliottcassidy2000/math/blob/288580442190ba1718fc3af32e40ac6d5689738e/research/bsd-secant-translation-torsion-fibers-and-uniform-reduction.md): the count of residue exceptions and the common bundle that carries the chosen pencil are distinct steps.
* [Prime-field simplex budget](https://github.com/eliottcassidy2000/math/blob/bb02162352b758675b06f3401c620f87f5ca02d9/research/shannon-bsd-prime-field-simplex-jet-index-and-auxiliary-height.md): one added global degree and the spurious local factor b_S^(q+1) are different costs. The result is a smaller candidate interface; it does not show the manuscript's global height comparison accepts the augmented line bundle.

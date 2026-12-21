# The first centerless rung is eight

Use the [seventh-rung decomposition](https://github.com/eliottcassidy2000/math/blob/f44af60dbb85c46889e43c1334d7029e22c2446f/research/gauss-ternary-wreath-seventh-rung-module.md): G₇=B×Q, with B=C₂³ and Q centerless. One does not need the order of Aut(Q) or even a description of its elements. The following general argument determines the next center.

**Lemma.** If Q is centerless and B is an elementary abelian 2-group of rank at least two, then Aut(B×Q) is centerless.

The center B is characteristic. Any automorphism induces an element of GL(B) on B and an automorphism of Q on the quotient; every such pair lifts independently. Over the identity on both, the only possible automorphisms are (b,q)↦(b+f(q),q) for f∈Hom(Q,B). Hence

    Aut(B×Q)=Hom(Q,B) ⋊ (GL(B) × Aut(Q)).

Both factors in the quotient are centerless. For GL over F₂ in dimension at least two, commuting with the elementary transvections forces a scalar, hence the identity. For Aut(Q), an automorphism α centralizing every inner automorphism satisfies Inn(α(q))=Inn(q); centerlessness of Q forces α(q)=q. Now a central element of the semidirect product projects to the identity, so is some f. Commuting with GL(B) forces f(q)∈B^GL(B)=0 for every q, so f=0.

**Application.** At rung seven, Q is the product of the complete order-432 factor and the centerless semidirect factor in the linked calculation. The lemma proves G₈ is centerless. Earlier centers, starting with G₀, were C₃, C₃, C₂, C₂, C₂², C₂⁴, C₂, C₂³; thus eight is the first centerless rung. This is for the ordinary automorphism iteration with canonical inner maps, not for a marked-normalizer tower. Centerlessness makes the inner map injective; it does not by itself make that map onto or assert that G₈ is complete. The usual finite centerless automorphism tower theorem gives eventual stabilization, but the first complete rung may be later.

The mechanism is not a numerical decline in center order. Rung seven splits off three bits independently of the remaining centerless group. At rung eight they can be changed by every basis transformation, leaving no nonzero central receipt invariant. In particular the observed low-stage regeneration cannot yield a hardwired forever-live branch in this example.

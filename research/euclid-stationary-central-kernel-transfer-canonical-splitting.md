# Transfer canonically separates the two stable extension registers

The [high-unit lift split test](https://github.com/eliottcassidy2000/math/blob/f8dbb3bdfa9a648c347118fb200f6fb5312b6713/research/euclid-stationary-central-extension-high-unit-rail-splitting.md) uses the row sum q(g)=Σ_h c(g,h) of a central cocycle. That quantity is the classical transfer on a lift of g, reduced modulo |H|N. In the stable regime it does more than test the particular rail: it gives a **canonical decomposition** into the power-carry and multiplier parts of H², unlike a choice of splitting of the universal coefficient sequence.

Fix a finite group H, prime p, a=v_p(|H|), and N_r=Z/p^r, with r≥a. Use additive notation in N_r. For any central extension Q of H by N_r and a section t, the transfer from Q to its central subgroup N_r is the product of the displacement terms on the quotient cosets. On t(g) the sum of those terms is q(g). On n∈N_r it is |H|n. Thus reducing modulo p^a makes it independent of the chosen lift, giving the homomorphism
```
q : H²(H,N_r) → Hom(H,Z/p^a).
```
Equivalently this follows from the direct cocycle identities δq=|H|c and q(c+δf)=q(c)+|H|f.

Let E_r be the canonical Ext¹(H_ab,N_r) subgroup of H²(H,N_r). Then **q restricted to E_r is an isomorphism**. To check, decompose the p-primary part of H_ab into cyclic factors C_(p^b). For a carry cocycle of value z modulo p^b on that coordinate, summing over H yields (|H|/p^b) z g_coord modulo p^a, with g_coord the canonical integer representative on that cyclic coordinate. The factor |H|/p^b is a unit times p^(a−b), so this maps the carry parameter bijectively onto the full homomorphism slot. Classes from the other primary parts of H_ab vanish for p-primary coefficients. The decomposition is used only to prove invertibility, not to define the map.

Consequently, writing M(H) for the Schur multiplier, there is a canonical isomorphism with both readouts explicit:
```
H²(H,N_r) → Hom(H,Z/p^a) ⊕ Hom(M(H),N_r),
                  [c] ↦ (q([c]), multiplier evaluation of [c]).
```
The zero-row-sum slice maps isomorphically to the multiplier term by the universal coefficient sequence. “Canonical” here means the transfer and universal-coefficient projection give the identification for the fixed coefficient quotient N_r→Z/p^a; it does not assert that arbitrary universal coefficient splittings in other regimes are natural.

For neighboring depths r→r−1 with r−1≥a, this identification commutes with reduction. The first term is unchanged. A multiplier summand C_(p^b) with r−1≥b has a label in Z/p^b through evaluation p^(r−b)z; its reduction corresponds to multiplying that label by p. Thus a tower of *coherent coefficient reductions* at arbitrarily large depth can retain arbitrary power-carry information but only the zero multiplier label: each multiplier slot is killed after b such reductions. This is a statement about coefficient-reduction compatibility, not about iteration of whole automorphism groups.

Finally at depths where the high-rail theorem applies, the rail splits on exactly the zero power-carry slice. At fixed q there are exactly |Hom(M(H),N_r)| named extensions, and each has the same forced order gain in its high-unit lifts. Nontrivial Schur-cover data alone cannot make the rail nonsplit. This identifies which of the two cohomological registers the next marked Aut read actually uses.

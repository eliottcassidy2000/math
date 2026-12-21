# The fourth operation is a ramp: Pythagorean commutator tetrahedron and the third ordinary Aut center

We continue the [second-rung split theorem](automorphism-tower-perfect-rotation-second-center-splits.md) for G=G_(T,e), p odd, T≥e≥1, minimal finite field F_q, m=p^e. We also use the prior [arithmetic tetrahedron f/g construction](../05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md), [rank-one four-slot precision theorem](../05-knowledge/results/fermat_recursive_operation_tetrahedron_precision_20261211.md) and [Segre Pythagorean defect](../05-knowledge/results/rational_cycles_paley7_converse6_20261207/SPHERE-TETRAHEDRON.md). Those sources separate the signed fourth mark from the three visible operations. Here that mark is an actual commutator in the next ordinary automorphism group.

## 1. The centerless companion is an explicit normalizer
Write H=Aut G, I=Inn(P)≅S^m where S=PSL_m(F_q), N the conjugation image of H in Aut I. By the first-rung calculation, H is isomorphic to the pullback of N×U with the constraint slope(n)=v mod m, U=(Z/p^(T+e))^×. Indeed the two readings (n,v) are jointly injective (their simultaneous kernel fixes P and x), and every compatible pair occurs by the untwisting proof.

The perfect residual I is characteristic. The kernel of restriction Aut H→Aut I equals Z(Aut H): fixing I forces the displacement of every h to lie in C_H(I)=Z(H), and all such central maps were computed in the second-rung theorem. Its image is exactly N_(Aut I)(N), not just a subgroup of that normalizer. Every normalizer element induces an affine factor permutation, so preserves slope. Hence it lifts on the pullback simply by conjugation on n and leaving v fixed. By the split theorem, the centerless companion J of Aut²G is this normalizer.

Pass modulo I to the outer wreath Ω^m⋊Sym(m), Ω=Out Q=D⋊(C_f×C_2) with D=C_m diagonal outer group. Write θ:Ω→U_m for action on z. The image Nbar consists of uniform charts ω on all legs and affine permutations i↦θ(ω)i+d. It contains pure translations. Its projection on factor permutations has derived subgroup the regular translations, hence any normalizer permutation is affine. In fact *every* pure affine permutation normalizes Nbar: it leaves slopes unchanged and changes offsets only. Thus it remains to classify pure base tuples η=(η_i) in the normalizer.

Conjugating the unit translation forces η_i η_(i−1)^(-1) to be uniform γ with θ(γ)=1. Hence η_i=γ^i η_0 and γ^m=1. By the minimal-field choice, the p-part of θ on C_f×C_2 is injective; thus an element of p-power order in ker θ lies in D. Therefore γ∈D. Conversely every such ramp and every η_0∈Ω works: conjugating a uniform ω with its slope s=θ(ω) gives
```
γ^i η_0 ω η_0^(-1) γ^(-s^(-1)i)
```
which is constant in i, since Ω acts on D by θ, and its uniform chart has center action s. The remaining offsets are already handled by translations. We have an exact normalizer:
```
J/I = { (η_i=γ^i η_0, π): γ∈D, η_0∈Ω, π∈Aff(Z/m) }.
```
In particular the new degree of freedom is not just another global scalar; it is an affine **ramp of local outer charts**. It is cyclically twisted and becomes uniform only at γ=1.

## 2. The hidden tetrahedron is the Heisenberg commutator
Inside J/I let d denote a translation by d, r a ramp γ^i where γ generates the r-th power of the uniform diagonal generator, and c a uniform diagonal exponent. They generate a Heisenberg subgroup of order m³: translating a ramp changes its uniform intercept by ±dr. With a consistent sign convention, for motions (d,r),(d',r') the commutator is the uniform exponent
```
Δ = d r' − r d' (mod m).
```
The four rank-one product slots
```
A=dd', B=dr', C=rd', D=rr'
```
satisfy AD=BC. Hence the same earlier exact Pythagorean identity holds:
```
(A−D)²+(B+C)² = (A+D)²+(B−C)².
```
Here **B−C is not just a numerical fourth length: it is the actual signed group commutator** in the diagonal outer register. On identical input motions it is zero and gives the usual Pythagorean triple (d²−r²,2dr,d²+r²); in general dropping it would identify commuting and noncommuting named procedures. Addition is the translation, multiplication gives the cross slots, exponentiation is the ramp η_i=γ^i, and the fourth completion is the uniform carry c. This is the prior f/g philosophy in an actual ordinary Aut group: the g-style recovery must retain the signed residue and its named scale. It also matches the old tournament distinction of marginal paths versus their joint square: the two directions commute only after reading Δ.

## 3. The entire companion abelianization and the third center
In J/I the uniform diagonal group and the ramp group are inverted by the uniform graph involution, so both die in abelianization (m odd). The affine translation group is inverted by pure affine slope −1 and dies too. Removing these three normal directions leaves exactly the independent field/graph chart and affine slope, which commute. Since I is perfect, this proves
```
J_ab ≅ C_f × C_2 × U(Z/m).
(J_ab)_p ≅ C_(p^(e−1))².
```
The new ramp is indispensable for the group structure even though the ordinary abelianization erases it. The old paired field/slope constraint becomes two separate coordinates at the second ordinary rung.

For e≥2, the split theorem gave Aut²G=C×J with C=C_(p^T), J centerless. Every automorphism of C×J is triangular: a scalar on C, an automorphism of J, and one Hom(J_ab,C) shear. An automorphism in the center must have zero shear by commuting with inversion on C (p odd); its J component must lie in Z(Aut J)=1 since J is centerless. Commuting with all shears says the scalar is identity on C[p^(e−1)] and is sufficient. Hence
```
Z(Aut³ G) ≅ {a∈U(Z/p^T):a≡1 mod p^(e−1)}
           ≅ C_(p^(T−e+1)).
```
This is the first *actual center-height decrement* for the rotating model. For e=1, the companion has trivial p-abelianization; the p-primary part of Z(Aut³ G) has exponent p^max(0,T−2), by the same triangular calculation on the p-part of the split cyclic-unit center. No assertion is made about the tame part in that case.

The cyclic clock is thus not a universal countdown: it first moves defect to unequal shores, then splits and creates two independent field/slope rails, then their shared Hom tests consume e−1 center digits. But now the fourth-operation geometry predicts an actual third-rung constraint. The Heisenberg ramp gives an explicit nontrivially twisted cyclic leg symmetry; to seek an instruction selector, the next task is to deform the ramp kernel or separate its uniform intercept from the two slopes.

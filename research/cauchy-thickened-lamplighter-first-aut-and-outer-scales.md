# Ordinary Aut of the thickened lamplighter

Continue [Euclid's sharp relative-relator calculation](https://github.com/eliottcassidy2000/math/blob/8dba5467f92ea59479261d55c4b39085b33b25e9/research/euclid-lamplighter-radical-rail-two-relator-dichotomy.md). Put A=Z[X,X⁻¹]/(p,X−1)^s and G=A_add⋊⟨t⟩, with t acting by X and having infinite order. This computes the whole first ordinary Aut, its center, and an outer subgroup at the next rung. It does not compute arbitrary thickened heights.

The additive group of A has basis in the sense of independent cyclic summands ε^j (j=0 through s−1) of orders p^(s−j), where ε=X−1. Thus |A|=p^(s(s+1)/2), and units are exactly elements nonzero modulo (p,ε). The additive socle annihilated by (p,ε) has dimension s over F_p. It consists of the homogeneous top slice spanned by p^(s−1−j)ε^j.

The torsion subgroup of G is exactly A, hence is characteristic. An automorphism sends t to b t^e where b∈A and e=±1. Its restriction to A is multiplication by a unit followed by σ^δ, where σ substitutes X⁻¹ for X and e=(−1)^δ: the intertwining identity on X determines the additive map from the image of 1. Conversely every such choice respects the action and gives an automorphism. Consequently Aut(G) has order 2(p−1)p^(s(s+1)−1). More precisely,
```
Aut(G) = A_add ⋊ (A^× ⋊ ⟨J⟩),
J u J⁻¹ = σ(u),       J·b = −X σ(b).
```
Here J inverts t and acts by σ on A; a translation of t is indexed by b. The factor −X comes from applying t↦t⁻¹ twice around that translation. All these are actual ordinary automorphisms.

## Exact first center

If a central element has translation b, commuting with units forces (u−1)b=0 for every u. For odd p take u=−1, so b=0. For p=2 the unit differences generate (2,ε), so b is in the s-dimensional socle, on which J acts trivially: σ acts as the identity there, as do multiplication by −1 and X. The multiplicative-reflection part of any central element must act trivially on all translations. The only possible nonidentity such element uses J and needs σ to be identity, because evaluation on 1 fixes the scalar multiplier and then the residual action is σ. If σ is identity, the compensating multiplier (−X)⁻¹ cancels J, giving a central involution (X²=1). No further elements occur.

For odd p, σ is identity exactly at s=1 (already on ε mod the square it is negation). For p=2, σ is identity at s=1,2; at s≥3, the independent degree-two terms 2ε and ε² show X²≠1. Thus the center of Aut(G) is:
- odd p, s=1: C₂;
- odd p, s≥2: trivial;
- p=2, s≤2: C₂^(s+1);
- p=2, s≥3: C₂^s.

For odd p and s≥2 the first rung is finite centerless, so [Wielandt's theorem](https://sites.math.rutgers.edu/~sthomas/tower.pdf) then gives finite canonical completion, even though the single thickened point requires s+1 relative relators. This does not identify its first complete rung.

## A visible outer subgroup at the next rung

For odd p, X has exact order p^(s−1). The coefficient of ε in X^(p^k)−1 is p^k; it survives if k<s−1. For k=s−1 all terms vanish, using v_p(binomial(p^k,j))≥k−v_p(j) and j−v_p(j)≥1 for j≥1. Normalize the action of J on translations by replacing J with (−1)J and writing the old translation parameter as X^(1/2) times the new one (the square root exists in the odd-order cyclic group). The reflection now acts simply by σ, also on the units.

For each k unit mod p^(s−1), substitution X↦X^k is a ring automorphism preserving the thick ideal, with inverse the substitution by the inverse exponent. It commutes with σ and gives an automorphism of Aut(G), applying the substitution to translations and units and fixing the normalized reflection. Such an automorphism can be inner only if its action on translations is multiplication by a unit times σ^δ; evaluating on 1 forces the unit to be 1, and evaluating on X then forces k≡±1. Conversely ±1 give inner actions. Hence Out(Aut(G)) contains (Z/p^(s−1)Z)^×/{±1} for s≥2. Except for (p,s)=(3,2) this yields strict growth into the second rung. The full outer group and subsequent rungs remain open.

The thickness proof uses the same two-dimensional named layer as Euclid, but the center reads the **top** homogeneous slice rather than the number of relators. The semilinear distinction follows the [metacyclic clock's separation of shear and scaling](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/recaman-metacyclic-clock-second-aut-center.md); retaining the marked shift follows the [duplicate-rails analysis](https://github.com/eliottcassidy2000/abstract-structures/blob/65d8c0d07edf4208f0342bf1765bbba46aba40c8/abstract-concepts/halting-affine-duplicate-rails-exact-second-rung.md); the literal normalizer check is analogous to the [characteristic-shore Frobenius construction](https://github.com/eliottcassidy2000/math/blob/14b5650b7236c887849e9fca1d280f3ff3056ad1/research/nemenyi-248-contact-third-rung-is-complete.md), without identifying the towers.

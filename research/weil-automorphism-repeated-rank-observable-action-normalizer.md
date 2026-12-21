# The named repeated-rank linear action has an exact normalizer ceiling

Use [the full-center correction and characteristic X seam](https://github.com/eliottcassidy2000/math/blob/11e9182dee722d09fda17ed39855ee76c641430d/research/automorphism-tower-kernel-full-center-and-characteristic-x-seam.md), the [exhaustive folded marked parameters](https://github.com/eliottcassidy2000/math/blob/7b962e24d955534e31066fe3679c935fc038e133/research/automorphism-tower-twisted-middle-marked-automorphisms-reduction.md) and [the old center action](https://github.com/eliottcassidy2000/math/blob/7b962e24d955534e31066fe3679c935fc038e133/research/automorphism-tower-twisted-core-rigidity-and-next-center-growth.md). Let Γ be the linear action image of G=M₁ on C, and let N be its normalizer among linear maps preserving Z=ker j₁. Write t=dim T, m=dim V and r=dim U₀. Then
```
N/Γ ≅ C₂² × (V* ⋊ GL(V)).
```
In particular at m=1 there are only **eight** possible linear action-normalizer cosets beyond the existing middle action. This bounds the visible coordinate part of a compatible pair; it does not say that these cosets all come from an automorphism of the middle group.

## Determine the full action image

Write Z=T⊕W, W=〈u,z〉, and E=C/Z=V⊕〈x〉⊕U₀, where x is the surviving X mark. Take the complemented ordinary coordinates supplied by the marked construction. The two diagonal images are independent:
- On Z, the group P is the *pointwise* stabilizer of W: arbitrary GL(T) and T→W shears. These are the bank centralizer and T-character parameters, chosen with identity old linear factor.
- On E, the action is the full GL(U₀) on the old natural mark and identity on V⊕〈x〉. Inner action of the old GL factor realizes it without changing Z.

The original U₀ mark in C is invariant, since it is the double commutator from the folded marked calculation. Thus no shear from this complemented natural summand into Z is possible. On the X summand the only displacement can be z: the other cross-maps kill the derived X mark. On V the displacement can be any vector of Z. All maps from V to Z occur independently in the joint diagonal kernel (use the three V→T, V→u, V→z channels). The pure X→z shear also occurs, by the inner X generator, which fixes V. Hence the joint kernel is exactly
```
S=Hom(V,Z) ⊕ Hom(〈x〉,〈z〉),
```
and the diagonal projection is onto P×GL(U₀). Each diagonal block fiber is a full S-coset; the permitted support conditions for all g give containment in that split block group. It follows that Γ is precisely S⋊(P×GL(U₀)) in these coordinates.

## Normalize the action, then quotient it out

A Z-preserving linear map has blocks (α,h;0,v). Since it normalizes Γ, α preserves W=Z^Γ and v preserves both the fixed space V⊕〈x〉 and the commutator image U₀ in E. The joint-kernel displacement rank at x is one, while at a vector with nonzero V component it is dim Z. Thus v fixes x and α fixes z. On V the map v is any invertible map plus a functional into x, and on U₀ it is any invertible map. These are precisely the diagonal pairs normalizing the shear space S and both action images.

The only restrictions on h are h|U₀=0 and h(x)∈W:
- Conjugate an element of the GL(U₀) factor. Off-diagonal entries on U₀ are not allowed in Γ, so h must vanish on its commutator span, which is all of U₀.
- Conjugate the center factor P. The X column of the resulting off-diagonal is allowed only in 〈z〉. Modulo W this forces h(x) to be fixed by all of GL(T), so h(x)∈W (the actual repeated rank has t≥2). Conversely W is fixed pointwise, so this is sufficient.
- No condition remains on h|V, because every V→Z shear is already in S.

These checks suffice by direct block multiplication. Now mod out by Γ. On Z, only the action of α on W fixing z remains, one binary choice. On E, the old linear factor disappears, leaving the GL(V) block with its V→x functional. In h, only h(x) modulo 〈z〉 remains, a second binary choice. These two bits are central and independent in the quotient: conjugation acts trivially on W/〈z〉, v always fixes x, and all new V terms created by products are in S. This gives the stated quotient and order 2^(m+2)|GL_m(2)|.

## The two central quotient bits do not lift as commuting involutions

Keep the actual vector x_lift. The three-plane U=〈z,u,x_lift〉 is preserved by the whole normalizer. If a is the W-transvection bit, and b the shift of x_lift modulo z, the restriction to U, in this order of basis, is
```
[1 a c]
[0 1 b]
[0 0 1].
```
Here c is an unrestricted old seam bit and is the only bit visible in Γ on U. These restrictions form UT₃(F₂), the dihedral group of order eight. The square has top-right entry **ab**, independently of c. In particular the two central generators in the quotient have no commuting representatives, and the exact normalizer sequence does not split. Any quotient involution with a=b=1 has **no ambient involution lift**.

This is also the only obstruction for an ambient quotient involution. Write the bank block as v_V=J₀ on V with x-functional ℓ; the quotient involution condition is J₀²=I and ℓJ₀=ℓ. If b=0, take h=0 and take α to be only the chosen W-transvection; the resulting block map squares to one. If a=0,b=1, choose a nonzero t₀∈T, take α to send t₀ to t₀+u and fix all other chosen basis vectors, and set h(x)=u, h(v)=t₀ℓ(v), h|U₀=0. Then α²=v²=I and αh+hv=0, using ℓJ₀=ℓ; again the lift squares to one. No statement here identifies which ambient quotient classes are realizable by a middle automorphism: this order obstruction concerns the quotient by Γ, not the projection (η,d)↦η.

The [pure-shear lift test](https://github.com/eliottcassidy2000/math/blob/400894d302eac870330911383c728d6d86cf9375/research/weil-automorphism-tower-repeated-rank-quotient-lift-obstruction.md) is still needed: an action-normalizer matrix does not supply a middle automorphism η. The distinction is like the [Prym fixed-base symmetry calculation](https://github.com/eliottcassidy2000/math/blob/4867b1bb68264262c87e64ca9441e29175bdf036/research/weil-riesel-prym-polarized-symmetry-and-fixed-base-gluing.md), where a local normal form still needs the global gluing mark. The [equivariant Smith layers](https://github.com/eliottcassidy2000/math/blob/b344c4886a8515ca5e7a2efce974a010ddafe990/research/weil-riesel-mixed-clock-equivariant-smith-layers.md) give another independent warning about replacing an action diagram by its group sizes. No recurrence or halting reduction is concluded.

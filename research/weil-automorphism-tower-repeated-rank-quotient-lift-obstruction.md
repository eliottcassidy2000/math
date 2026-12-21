# Pure shears force the full center action before the quotient lift test

Use [the corrected full-center kernel](https://github.com/eliottcassidy2000/math/blob/11e9182dee722d09fda17ed39855ee76c641430d/research/automorphism-tower-kernel-full-center-and-characteristic-x-seam.md), together with [the repeated-rank pair exhaustion](https://github.com/eliottcassidy2000/math/blob/7b962e24d955534e31066fe3679c935fc038e133/research/automorphism-tower-envelope-restores-active-gl5-exhaustion.md). **Correction to the first draft:** the kernel of j₁ is the entire old center Z, not its two-dimensional pointwise-fixed space W. The group action on Z cannot be discarded. Keeping the entire Z yields an exact reduction: prescribed pure shears force the unknown center intertwiner uniquely, after which one solves a cocycle equation on the smaller quotient action.

## The two-stage test

Set G=M₁, E=im j₁≅C/Z, and choose any linear section of E in C. In Z⊕E write
```
R_g = [ B_g  δ_g ]      δ_g:E→Z.
      [ 0    A_g ]
```
For η∈Aut(G) preserving E, its restriction v=η|E intertwines A_g with A_(ηg), because E carries conjugation. Write a candidate lift as d=(α,h;0,v). The conditions are α∈GL(Z), α B_g=B_(ηg)α, and
```
α δ_g + h A_g = B_(ηg) h + δ_(ηg) v.
```
To find α, first require η to preserve both action kernels (necessary for every lift), and let K be their intersection. For k∈K the required equation is simply α δ_k=δ_(ηk)v, independent of section. In the actual repeated-rank model the V→T, V→u, V→z pure channels independently send one bank coordinate to **every vector of Z**; these act trivially on both the center and E. Therefore α is uniquely determined by the pure-shear equations, or they reject η. For instance one may choose a bank coordinate v₀ and elements k_i realizing the displacements of v₀ along a basis z_i of Z; then α(z_i)=δ_(ηk_i)(v(v₀)). Check invertibility, all pure-shear equations and the intertwining condition for the reconstructed α. This requires no enumeration of candidate automorphisms of the rank-seven center.

Now put θ_g=(αδ_g−δ_(ηg)v) A_g⁻¹. By block multiplication θ_(gg')=θ_g+B_(ηg)θ_(g')A_g⁻¹. It vanishes on K, so it descends to a cocycle on **G/K** acting on Hom(E,Z) by h↦B_(ηg)hA_g⁻¹. A compatible pair exists exactly when θ_g=B_(ηg)hA_g⁻¹−h for every generator of that quotient. Changing section changes the residual only by a coboundary. The solution set, if nonempty, has size 2^(2m+2) by the corrected kernel calculation. With dim T=t and old natural mark dim U₀=u₀, the coboundary matrix has rank (t+2)(m+1+u₀)−(2m+2); it depends on the full center, not just W. No classification of all accepted η is asserted.

## The residual test cannot be dropped in general

Let E=F₂³ with basis e₁,e₂,e₃ and G=E⋊〈q,k〉. Here q,k are commuting involutions, q sends e₂ to e₂+e₁ and fixes e₁,e₃, and k is central. Let C=F₂w⊕E with projection j:C→E⊂G. On C the E-factor acts trivially, q has the block-diagonal action, and k adds the e₃ coordinate to w. These are commuting actions and j is equivariant. The automorphism η fixing E,k and sending q to qk passes the pure-shear test with α=v=I. At q the equation asks for the nonzero e₃ functional to equal h(A_q−I), which vanishes at e₃. There is no lift. This only shows necessity of the residual test in general; it does not assert a nonzero residual for the particular repeated-rank tower.

The [observation/gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivates keeping maps rather than dimensions; the [Prym fixed-base test](https://github.com/eliottcassidy2000/math/blob/4867b1bb68264262c87e64ca9441e29175bdf036/research/weil-riesel-prym-polarized-symmetry-and-fixed-base-gluing.md) is a separate pointwise-action test before gluing; and the [mixed-clock equivariant Smith layers](https://github.com/eliottcassidy2000/math/blob/b344c4886a8515ca5e7a2efce974a010ddafe990/research/weil-riesel-mixed-clock-equivariant-smith-layers.md) distinguish a list of sizes from its compatible action. No halting simulation or recurrence is claimed.

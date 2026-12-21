# Pure shears force the kernel action; a smaller quotient decides liftability

Start from [the repeated-rank pair exhaustion](https://github.com/eliottcassidy2000/math/blob/7b962e24d955534e31066fe3679c935fc038e133/research/automorphism-tower-envelope-restores-active-gl5-exhaustion.md) and [Euler's 2m+2-dimensional kernel over the identity](https://github.com/eliottcassidy2000/math/blob/7b962e24d955534e31066fe3679c935fc038e133/research/euler-automorphism-tower-repeated-rank-kernel-maps.md). We can reduce the nonidentity lift test to a pure-shear test followed by one linear system on the quotient action. It neither assumes nor proves that every marked middle automorphism lifts.

Let G=M₁, W=ker j₁, J=im j₁, viewed as an F₂-space with G acting by conjugation. Use the equivariant exact sequence W→C→J with W fixed pointwise. Choose any linear section, so the actions on C=W⊕J are
```
R_g = [ I  δ_g ]        A_g acts on J,    δ_g:J→W.
      [ 0  A_g ]
```
If η∈Aut(G) preserves J, write v=η|_J. It intertwines A_g with A_(ηg) automatically. Any linear d compatible with j₁ has blocks (α,h;0,v), with α∈GL(W), h:J→W. Equivariance is equivalent to the exact equations, in F₂,
```
α δ_g + δ_(ηg) v = h(A_g−I)       for every g∈G.
```

## First compute α, then discard the pure-shear subgroup

Write K=ker(G→GL(J)). It is preserved by any η preserving J. For k∈K, δ_k is independent of section, and the right side of the equation is zero. Thus η must simultaneously match the named pure shears: α δ_k=δ_(ηk)v. This is a linear test, and it determines α uniquely whenever the images of these shears span W. In the repeated GL5 state they do. The [center-action calculation](https://github.com/eliottcassidy2000/math/blob/7b962e24d955534e31066fe3679c935fc038e133/research/automorphism-tower-twisted-core-rigidity-and-next-center-growth.md) gives the two pure T channels independently: take only the T→u shear in the bank centralizer, or only a T-character in the middle character μ to give T→z. They act identically on the other marked coordinates, so lie in K. Both channels are needed. Once the pure-shear equations pass with invertible α, no search over the six GL(W) options remains.

Put θ_g=(αδ_g+δ_(ηg)v)A_g⁻¹. Block multiplication shows θ_(gh)=θ_g+θ_h A_g⁻¹. It vanishes on K after the first test, so it descends to a cocycle on **G/K**, with the latter acting on Hom(J,W) by precomposition by A_g⁻¹. A lift exists exactly when that cocycle is a coboundary: θ_g=h(I−A_g⁻¹). Solve the equations on generators of the image G/K. Changing the chosen section only changes the residual by a coboundary. Thus this is a test on explicit smaller linear data, not an enumeration of Aut(C).

If the residual is soluble, the choices form a translate of Hom(J/[G,J],W). In the repeated-rank state dim(J/[G,J])=m+1 because W⊂[G,C] and Euler's computed coinvariant has that dimension. Consequently every accepted η has exactly 2^(2m+2) lifts. The residual coboundary map has rank 2(dim J−m−1)=2(dim T+dim U₀), independent of m. The bank enlarges the fiber, but not this linear-system rank at the fixed linear sizes.

## Pure shears alone are genuinely insufficient in a marked module

A small example retaining the marked-group compatibility shows why the residual step cannot simply be dropped in general. Let J=F₂³ with basis e₁,e₂,e₃ and G=J⋊〈q,k〉, with q,k independent involutions, q acting by e₂↦e₂+e₁ and fixing e₁,e₃, and k central. Let C=F₂w⊕J, with projection j:C→J⊂G. On C the J-factor acts trivially, q acts by the block-diagonal action, and k adds the e₃ coordinate to w. These actions commute and j is equivariant. The automorphism η fixing J and k and sending q to qk passes the pure-shear test with α=v=I. But at q the equation asks for the nonzero e₃ functional to equal h(A_q−I), which necessarily vanishes on e₃. There is no lift. This demonstrates the distinction in a small model; it does not classify the residual cocycles in the actual repeated-rank state.

The [observation/gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivates keeping a map, not just dimensions; the [Prym fixed-base test](https://github.com/eliottcassidy2000/math/blob/4867b1bb68264262c87e64ca9441e29175bdf036/research/weil-riesel-prym-polarized-symmetry-and-fixed-base-gluing.md) similarly forces a pointwise action on one mark before considering global descent; and the [mixed-clock equivariant Smith layers](https://github.com/eliottcassidy2000/math/blob/b344c4886a8515ca5e7a2efce974a010ddafe990/research/weil-riesel-mixed-clock-equivariant-smith-layers.md) distinguish a split list of sizes from the compatible action. No simulation of halting or eventual periodicity is claimed.

# A Boolean-degree obstruction to nonmonomial binary hyperplane banks

**Theorem.** Let e≥5, q=2^e, and consider the projected rank-(2e+1) binary mixed-cover model: q small e-spaces double-cover their nonzero support D in X⊕Y with dim X=dim Y=e, and q/2+1 pairwise-disjoint-off-zero large e-spaces partition the remaining nonzero points. Suppose the small support in every nonzero fiber over X is a hyperplane of Y, and there is no small support in the vertical fiber over 0. Then its hyperplane normal map φ:X→Y* (extended by φ(0)=0) is a permutation. A mixed cover of this form forces φ to have Boolean algebraic degree exactly e−1. In addition, at least two of the large spaces must be transverse to the vertical, whether or not φ is monomial.

This extends the degree obstruction beyond the [cyclic-trace monomial banks](https://github.com/eliottcassidy2000/math/blob/e936b55a1e7894d019185b1c8880768446c7ba77/research/binary_mixed_covers_cyclic_trace_ddho_obstruction.md). It applies only to hyperplane support fibers, not arbitrary binary dual hyperovals. See [Dempwolff's paper](https://msp.org/iig/2013/13-1/iig-v13-n1-p09-s.pdf) for the link between doubly dual hyperovals and bent supports.

## Fourier gives a permutation, not just a normal function

Write A and B for the sums of the projected small and large indicator functions. At nonzero points A+2B=2, and at zero the same sum is 2q+2. Each e-space indicator Fourier transforms to q times its annihilator indicator (unnormalized transform). Thus A^⊥+2B^⊥=2·1+2q δ₀ in the dual. Off zero, A^⊥ is either 0 or 2.

On the other hand A=2·1_D+q δ₀. At a nonzero dual point (0,η), where η∈Y*, the Fourier transform of a nonzero fiber is q/2 if η is that fiber's normal and zero otherwise. Consequently A^⊥(0,η)=1+#φ⁻¹(η). It must be 2, so every nonzero normal occurs exactly once.

## Transversality detects the top-degree component

A transverse large space is the graph y=Cx of a binary linear map. Avoiding D requires φ(x)(Cx)=1 for every nonzero x. Summing in F₂ shows that the mixed moment M=sum_x x⊗φ(x) cannot be zero. Indeed the sum of the left side is its contraction with C, while the right side sums to one.

Each coordinate of a permutation is balanced and hence has no degree-e monomial in its Boolean polynomial. Then sum_x x_i φ_j(x) reads exactly the coefficient of the monomial omitting variable i. Therefore M=0 if and only if all coordinates have degree at most e−2. It remains to show at least two transverse large spaces are forced; that proves the degree claim.

## A shear has no hyperplane-sized projection

Define the linear-component space E={y∈Y : x↦φ(x)(y) is linear}. A large space meeting the vertical in a line K=⟨y⟩ has a hyperplane P as its projection. Since both points in its vertical fiber must avoid D, we have φ(x)(y)=0 on P. As φ is a permutation, this function is balanced and its zero set is exactly P. Over F₂ it is then a linear functional. Thus y∈E, and distinct such large spaces must use distinct nonzero y.

If dim E≥e−1, a choice of independent linear coordinates puts φ in shear form
`φ(u,v)=(u,v+g(u)), u∈F₂^(e−1), v∈F₂, g(0)=0`.
Indeed the first e−1 linear coordinate functions have rank e−1, and bijectivity forces the last bit to permute the two inputs over each u. For a specified candidate with k=1, choose those e−1 coordinates to include y (this is possible even if φ is wholly linear). Then its projected hyperplane is U×F₂ with dim U=e−2. Choose a linear representative C for the large space over this projection. Put h(u,v)=[(u,v)≠0] and use additive notation. It must satisfy
`h(u,v) = Q₀(u,v) + g(u)(ell(u)+c v)`,
where Q₀ is the degree-at-most-two pairing (u,v)·C(u,v), and ell(u)+c v is the last coordinate of C.

For u=0,v=1 this gives c=1. Differencing along v now forces g on U to be δ₀(u)+a(u) with a affine linear, because h(u,0)+h(u,1)=δ₀(u). At v=0 the term δ₀(u)ell(u) vanishes identically. Thus h(u,0) has degree at most two, as a sum of Q₀(u,0) and a(u)ell(u). But h(u,0)=[u≠0] has degree dim U=e−2>2. Contradiction. There are no k=1 spaces in this case.

## The vertical budget forces transverse spaces

Put n_i for the number of large spaces with vertical intersection dimension i. Since they partition the vertical, sum_i (2^i−1)n_i=q−1 and sum_i n_i=q/2+1. Each i≥2 spends at least three, so
`3n₀ + 2n₁ ≥ q/2 + 4`.

If dim E≤e−2 then n₁≤q/4−1, so n₀≥2. If dim E≥e−1, the shear argument gave n₁=0, so n₀≥ceil((q/2+4)/3). Both force at least two transverse graphs. In particular any φ of degree at most e−2 is excluded. For example, the genuinely nonlinear nonmonomial shear φ(u,v)=(u,v+u₁u₂) is excluded in every e≥5; it is not necessary to know whether it supports a family of small graphs in the first place.

[Replay](replay.js) checks the Boolean derivative obstruction and the moment/degree equivalence on all zero-fixed shears with four base bits. This is a structural restriction on finite registers, not prime cancellation.

## Duality keeps the hyperplane format exactly

Once the normal map is a permutation, the same Fourier calculation at all dual points gives
`A^⊥(ξ,η)=1+(-1)^(ξ·φ^(-1)(η))` for η≠0.
For η=0 and ξ≠0, the transform of 1_D is −q/2 because the nonzero x characters sum to −1, hence A^⊥=0 there. Thus the dual bank also has one hyperplane over every nonzero input, with normal map φ^(-1). Its first mixed moment is the transpose of the primal moment by changing variables. The maximum-degree test therefore applies in both directions, without making any choice of coordinate decomposition for the individual projected rows.

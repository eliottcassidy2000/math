# Top quadratic shears give the first wild jump in every thick affine simplex

Let p≥5, d≥1, R=Z[y_1,…,y_d]/m^(t+1) with m=(p,y_1,…,y_d) and t≥3. Write H=R^×⋊Aut_ring(R), acting on A=R_add. [The multivariate characteristic-translation test](https://github.com/eliottcassidy2000/math/blob/4f0427e59c5ff450b60071b99ab3814b54153520/research/euclid-thick-affine-simplex-complete-through-p.md) gives ordinary Aut via the additive normalizer. This extends [Euler's one-variable top quadratic calculation](https://github.com/eliottcassidy2000/math/blob/b9bca8e1356382b05d4d1e7e7f36e2e7c971bec7/research/euler-thick-affine-top-layer-quadratic-shear-count.md) to every number of variables.

Let Q(v) be the quadratic part of v modulo p, in Sym²(V) with V spanned by Y_i. Given a linear map L:Sym²(V)→m^t, modify an additive rail by g(v)=v+L(Q(v)). This is invertible because Q vanishes on m^t. Write U for the top symbol of p, Y_i for that of y_i, and W_i=Y_i^p−U^(p−1)Y_i. Exactly the following vector space of maps gives normalizers:

    direct sum over k≤floor(t/p), k≡2 mod (p−1), of
    U^(t−pk) Hom_GL_d(F_p)( Sym²(V), Sym^k(W) ).

Here W is the natural span of the W_i. Consequently the exact dimension of this shear space is zero up to t=2p−1, one for 2p≤t<p(p+1), and two for p(p+1)≤t<p(2p). In particular at thickness 2p+1 a strict ordinary jump occurs in **every** dimension. This is not a claim that this is the first strict jump in higher dimensions, nor a determination of the full normalizer or its terminal rung.

## Exact normalizer test for this form of shear

The affine substitutions y↦B y+p c act on the top layer by Y↦B Y+cU, but on Q they act by Sym²(B) (reduce mod p). A shear fixes 1 and every y_i. Conjugation of a pure affine substitution by the shear still has the original images of 1 and the y_i, since those images have Q=0. Thus if it belongs to H it is the original substitution. This forces L to be equivariant for the affine group, with the translation subgroup acting trivially on its domain.

Conversely assume this equivariance. In conjugating a substitution σ, the terms involving Q(v) cancel by equivariance on its affine tangent action. What is left is L applied to the quadratic part of σ(y_i), multiplied by the corresponding linear coefficient of v. This is realized by adding those top-layer terms to σ(y_i). In conjugating multiplication by a unit u, the constant/linear/quadratic product rule leaves precisely

    v₀ L(Q(u)) + L(u₁ v₁),

where constant and linear terms are taken modulo p. It is realized by adding L(Q(u)) to the multiplying unit and composing with the variable corrections y_i↦y_i+u₀^(-1)L(u₁Y_i). Top-layer terms kill m, so these corrections add no unwanted higher terms. Thus the shear conjugates every generator of H into H, which gives equality since the group is finite.

The invariants of Y↦Y+cU on the top polynomial ring are F_p[U,W_1,…,W_d]. Indeed divide successively by the monic polynomials defining W_i; over F_p(U,W_1,…,W_d) the remainder has degree <p in each Y_i and is invariant under p separate shifts in that variable, forcing it to be constant in the variable. GL_d acts on W naturally because its entries lie in F_p. The scalar matrix forces k≡2 mod (p−1), yielding the displayed sum. Nonzero maps give distinct outer classes because the shears fix 1 and all y_i and therefore meet H trivially.

## The first two slots are each one-dimensional

For k=2, diagonal matrices force an endomorphism to be diagonal on every monomial. Permutations and y_i↦y_i+y_j force all diagonal entries equal. Equivalently the first generator sends Y_iY_j↦W_i W_j.

For k=p+1, a pure square Y_i² can only map to a combination of W_i^(p+1) and W_i² W_j^(p−1) for j≠i, by diagonal weights. The subgroup fixing Y_i includes W_j↦W_j+W_i. Invariance kills each latter coefficient, by inspecting W_i³ W_j^(p−2), whose multiplier p−1 is nonzero. Permutations identify the remaining coefficients. Polarization now determines the map on mixed monomials: the second generator sends Y_iY_j↦(W_i^p W_j+W_i W_j^p)/2. It is equivariant by the p-th power identity over F_p. This proves the dimension statements (the case d=1 has no spectators and follows immediately).

## Every top-congruence normalizer is of this form after normalization

This extends [Lagrange's one-variable top kernel](https://github.com/eliottcassidy2000/math/blob/9a7d3cb87361039d099a9d9aae6db540baad97cb/research/lagrange-thick-affine-exact-top-congruence-kernel.md). Suppose a normalizer g acts identically modulo m^t. Its values on 1 and on each variable differ by top terms. There is a unique semilinear top-congruence element of H with these same values: take u=g(1) and let the substitution send y_i to u^(-1)g(y_i). Remove it. Now g=1+D fixes 1 and all y_i, and D is additive with image in m^t, hence factors through reduction modulo p as an additive map.

For each i conjugate multiplication by 1+y_i. The conjugate, determined by its values on 1 and all y_j, is multiplication by 1+y_i followed by the substitution y_j↦y_j+D(y_i y_j), written in the action convention a↦(1+y_i)σ(a). Indeed its value on y_j must be g((1+y_i)y_j), and the inverse of 1+y_i acts as 1 on m^t. Apply the intertwining equality to any monomial f of degree at least two. The top substitution leaves f fixed, and multiplication by 1+y_i leaves D(f) fixed. The two sides therefore differ by precisely D(y_i f), forcing it to vanish. This pins all monomials of degree at least three, leaving exactly the quadratic part, with no need to assume beforehand that D annihilates the top degree.

The top-congruence kernel consequently has exactly (d+1)·binom(t+d,d) semilinear digits plus the dimension of the quadratic shear space calculated above. This counts the kernel of reduction, not the image or liftability of a nontrivial lower-level normalizer.

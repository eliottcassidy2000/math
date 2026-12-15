# The first Roth graph carry recovers the projective slope

This is an exact two-coordinate chart calculation for the graph relation of the released Effective Roth argument, not a common higher-coordinate terminal witness. The [source graph](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M75506.lean#L99-L116) is Z=F(X,Y) in Witt coordinates. Use length two, with raw heads x,y and second coordinates x₁,y₁. Write f for F mod p. The first non-head graph coordinate is exactly

  z₁ = f_X(xᵖ,yᵖ)x₁ + f_Y(xᵖ,yᵖ)y₁ + C_F(x,y),
  C_F = (F(xᵖ,yᵖ)−F(x,y)ᵖ)/p mod p.

This follows by expanding the second ghost component over Z before reducing modulo p (the linear contributions after dividing by p are the indicated derivatives). Changing the integer coefficient lift by pG adds the base polynomial G(xᵖ,yᵖ), which does not change the generated algebra.

## When the carry is already in the powered heads

Let U=xᵖ,V=yᵖ. Then C_F∈Fp[U,V] iff the exponent vectors of the nonzero monomials of f are all in a single coset modulo p. To prove necessity, differentiate:

  ∂x C_F = f_X [(x f_X)^{p−1}−f^{p−1}],

and similarly for y, since f_X(xᵖ,yᵖ)=f_X(x,y)ᵖ. If f_X is zero, every x exponent is zero modulo p. Otherwise vanishing means (x f_X/f)^{p−1}=1, so x f_X/f is a nonzero constant of Fp and all x exponents are congruent to that constant. Apply the y test too. Conversely this congruence in each coordinate makes both derivatives zero and the polynomial then lies in Fp[U,V]. The zero polynomial case is immediate. In particular p>d makes the powered-head criterion equivalent to f being a single monomial (apart from f=0). At the squarefree good primes of the released degree d≥3 gate, f cannot be a monomial.

## The exact chart and its exceptional locus

For homogeneous F of degree d, invert V and set t=x/y. Write C_F=Vᵈ H(t). In A=Fp[U,V,V⁻¹], let B=A[t]/(tᵖ−U/V) and take H(t) modulo tᵖ−U/V. Then B is free of rank p over A. Whenever C_F is not a base polynomial its fraction-field degree is exactly p, and adjoining it recovers *precisely* t at the generic point, not both raw heads: tᵖ=U/V and Fp(U,V)(t) has degree p. This is a purely inseparable register, different from the étale root carrier.

Integrally on this chart, the exact condition for the single marked carry to generate B locally is that the power-basis determinant for 1,H,…,H^{p−1} be a unit. After pulling back along A→B, this determinant is exactly H'(t)^{p(p−1)/2}. To see it, write the second copy of t as t+ε in B tensor_A B=B[ε]/εᵖ. Translation from the original monomial basis to the ε basis has determinant one. Replacing the H powers by powers of H(t+ε)−H(t) also has determinant one. The latter transition has diagonal 1,H'(t),…,H'(t)^{p−1}. The subalgebra A[H] is the span of these p powers because Hᵖ∈A. So the derivative gives the exact failure locus, not just a sufficient open set. Here H' equals f₀'[(t f₀')^{p−1}−f₀^{p−1}] with f₀(t)=f(t,1); this is the ordinary derivative, unchanged by reduction modulo tᵖ−U/V. The analogous chart at U≠0 switches X and Y.

For example, F=x²+y² over p=3 gives H(t)=−(t⁴+t²) and H'(t)=t(1−t²) in F₃. Over V≠0 the exceptional base equation is (U/V)(1−(U/V)²)=0. Thus generic recovery is not an everywhere straightener, even at squarefree good reduction.

## Reconstruction boundary

The [common powered-head chart obstruction](https://github.com/eliottcassidy2000/math/blob/2635c2bf844ef7393dd29ce247e34ff76a783866/research/absolute_shtuka_released_roth_head_sector_weight_obstruction_20261215.md) was sharpened by [Euler's exact balanced filtration](https://github.com/eliottcassidy2000/math/blob/eff1c510359ef32000797837e6349935371ee79d/research/roth-head-sector-vanishes-on-balanced-source-weights.md). The first graph replacement already adds a provably nontrivial term: discarding the raw projective slope makes even this relation impossible to express using the powered heads and independent second coordinates. Keeping the single normalized nonlinear carry repairs the generic graph chart, with the displayed determinant tracking its integral exception. This does not prove that this level is sufficient for the branch intersection, bound the witness, or build an absolute shtuka.

Archive: [explicit Frobenius addresses](https://github.com/eliottcassidy2000/abstract-structures/commit/47f7ce6ac33affcc82fb6516bad99842f66fe5fb), [carry banks and digit-state prices](https://github.com/eliottcassidy2000/translations/commit/d7c4d430095bc036eeee5e6d38bc8be217965dfa), and [first-return chord dilation](https://github.com/eliottcassidy2000/each-problem/commit/3881bd6d7d5d7a3199703615b2370ade376d001b) suggest the distinction between a generic address and the integral read. The [three-rigid-phase seam numeral](https://github.com/eliottcassidy2000/numerology/commit/ae82973c094d63cc5a1afaac62f49b5328085ca2) is unrelated evidence-wise.

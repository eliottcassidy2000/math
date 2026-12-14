# The zero-augmentation binary clock stops by 3D/2+1 digits

[Neményi's four-tap construction](https://github.com/eliottcassidy2000/math/blob/945d8143717bc251b118971169e9da7f8b6adfe8/research/nemenyi_rule90_frobenius_precision_exponential_lower_bound_20261214.md) passes 3D/2−h digits on width D=2^h (h≥3) without an exact lift. The previous general upper test was [2D digits](https://github.com/eliottcassidy2000/math/blob/019c0729e008e19d393e2a4ff4b413f093edd5d6/research/rule90_general_prime_clock_frobenius_finite_recognition_20261214.md). On the zero-augmentation component over Z₂, **3D/2+1 digits suffice**. This narrows the gap to h+1; in width eight the first universally decisive zero-branch precision is in [12,13]. The argument uses the entire chain of subclock relations, not just the fact that the top value is nilpotent modulo the test precision. It is a finite local result, not absolute shtuka descent.

Let K_d=Q₂(ζ_(2^d)) and choose compatible primitive roots. Let R=Z₂[C_D], U∈R, and assume σ(U)−U²∈2^r R where σ(J)=J² and U(1) is even. Write x_d for U at the primitive 2^d-th root (x_0 is augmentation), and x=x_h. At each step x_d²≡x_(d−1) mod 2^r in O_h. Iteration gives x^(2^j)≡x_(h−j) at the same precision. Augmentation gives x_0−x_0²∈2^r Z₂, so x_0≡0 mod 2^r. Therefore c=v₂(x)≥r/D.

Assume r≥3D/2+1. The lower-clock image L of U is divisible by 4 by the old theorem with e=2 and lower width D/2. If v₂(x)≥2 as well, the one-digit gluing estimate shows U≡0 mod 2, as desired. Thus a nonzero seed would require 3/2<c<2. We show this is excluded: the valuation must be a half-integer.

## A quantitative peeling step

Suppose x is within valuation M of ζ_D^b y for some y∈K_d, d≥3, with v(y)=c and M>c+1. Start with y=x, d=h, and infinite M. Put ℓ=h−d+1 and L_pow=2^ℓ. The L_pow-th power of the monomial factor ζ_D^b lies in K_(d−1). Repeated squaring of two quantities with the same valuation and relative error greater than 1 increases the relative error valuation by one at each step: factor the difference of squares and use that their sum has valuation precisely one higher than either term. It follows that y^L_pow is close to an element of K_(d−1), with relative error valuation at least

    e = min(r − L_pow·c, M−c+ℓ).

For the nontrivial involution τ of K_d/K_(d−1), the ratio ρ=τ(y)/y then satisfies v₂(ρ^L_pow−1)≥e. Factoring over the L_pow-th roots of unity and choosing the closest one ξ gives v₂(ρ−ξ)≥e−ℓ: the sum of the distances in valuation to all other roots is bounded by v₂(L_pow)=ℓ, by the derivative at ξ. If e−ℓ>1, then ξ∈K_d, since every conjugate over K_d would otherwise also be within valuation >1 of the same ρ, impossible for distinct 2-power roots. Also ξτ(ξ)=1, because ρτ(ρ)=1 and the only 2-power root within valuation >1 of 1 is 1 itself. On the roots in K_d, τ acts by the exponent 1+2^(d−1); for d≥3 the norm condition has only the solutions ξ=±1 (the exponent 2+2^(d−1) has valuation one).

Consequently one of (y+τy)/2 and (y−τy)/2 approximates y to valuation at least c+e−ℓ−1. The first is in K_(d−1); the second is ζ_(2^d) times an element of K_(d−1). Absorbing the possible extra monomial into ζ_D^b completes the next reduction with precision at least

    M_new = min(r−(L_pow−1)c−ℓ−1, M−1).

## Iterate down to the quarter-clock

At the last peel ℓ≤h−2 and L_pow≤D/4. With c<2, every newly introduced bound on M is greater than r−D/2−h+3, and subsequent steps can subtract at most h−3. Thus the working error remains greater than r−D/2−2h+6≥D−2h+6≥8. These bounds also verify e−ℓ>1 on every step, so the assumptions used by the induction are satisfied. At the end x is within valuation >2 of a root-of-unity multiple of an element of K_2=Q₂(i). The valuation of x equals that of the latter element and is a half-integer, contradicting 3/2<c<2. Hence every solution at the stated finite precision has zero seed on the zero-augmentation branch.

The key transfer from the archive is to quotient one **marked** parity rail only after identifying it: [the finite joint Kummer chart](https://github.com/eliottcassidy2000/math/commit/85e6a75bae20cc66c92c557aa67f253d0acc2dcb) supplies the shared-residue loss, [the signed Pascal clock's unit branch](https://github.com/eliottcassidy2000/abstract-structures/blob/d4fc91efed357947fda66a5dfc4564be7176574a/abstract-concepts/rule90-clock-sharp-unit-frobenius-digits-and-mod4-count.md) supplies the contrast with quick unit peeling, and [the Petersen marked cover](https://github.com/eliottcassidy2000/math/commit/12990671b75180477e70756b43697d6f270bbebd) suggests preserving the orientation tag (the ± choice) before contracting the rail. The finite stopping digit is not yet exact.

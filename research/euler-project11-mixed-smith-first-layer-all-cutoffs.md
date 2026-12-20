# The first mixed Smith layer at every binary degree cutoff

In [the mixed integral translation model](https://github.com/eliottcassidy2000/math/blob/f24315154eee2f3c1c2ca6b7450d26f416568d10/research/hadamard-project11-integral-depth-one-translation-smith.md), take exactly one odd step and one even step of valuation s, over Z₂ on polynomials of degree <N. For N≥2 the nonzero Smith valuations sum to
```
(N−2)s + v₂((N−1)!(N−2)!),
```
and exactly floor(N/4) of them equal the minimum possible valuation s. All remaining nonzero factors have strictly greater valuation. This gives the first mixed layer at *every* cutoff, not the full Smith list.

As in Hadamard's reduction, divide out the scalar 2^s and strip commuting integral units to obtain Δ₁D. Over F₂ the derivative sends x^(2j+1) to x^(2j), and vanishes on even monomials. Hence its image consists of polynomials in Y=x² of degree less than L=floor(N/2). On this image Δ₁ is simply Y↦Y+1 minus the identity. Put V=Y²+Y. The monic degree basis V^i, YV^i spans the truncation, and the difference kills V^i and sends YV^i to V^i. The rank is therefore floor(L/2)=floor(N/4), which counts exactly the unit Smith factors of the stripped map. This is a marked two-to-one degree projection, rather than the ordinary repeated-factorial diagonal.

Over Q₂, the map onto the subspace of degrees <N−2 is triangular on inputs x²,…,x^(N−1), with leading coefficients e(e−1). The constant and linear inputs vanish. Restoring the scalar and multiplying those diagonal entries proves the sum formula. E.g. degree <4 has one valuation s and the other s+2, agreeing with the smallest mixed example; degree <8 has two valuations s, regardless of the choice of the odd step and the unit part of the even step.

This uses ordinary polynomial translation at depth one. It does not assert the same layer for higher Witt gluing.

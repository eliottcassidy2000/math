# One normal hyperbola parameter detects every mixed bit, at any degree

[Euler's one-parameter theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4b33534f5162069e2367d4a783b78d17625a6345/research/euler-project11-tame-hyperbola-one-parameter-normal-basis.md) recovers the 27-bit first window from a fixed normal parameter. The result holds for the **entire line-even invariant register**, and the parameter condition is exact. For any chosen nonzero parameters Z⊂F_q, the translated hyperbola tests at all centers detect every mixed bit if and only if the Frobenius conjugates of the parameters span F_q over F₂. Thus a single parameter works exactly when it is normal. The full F32 mixed quotient has **114 bits**, not just the first-window 27.

## Translating common digits is an additive group action

Use q=2^g with g≥2. On a line-even monomial, separate the bit positions into exclusive X positions A, exclusive Y positions B, and shared positions C. Write the monomial as its exclusive factor times ∏_(i∈C) U_i, with formal U_i=X^(2^i)Y^(2^i). Different exclusive patterns and shared subsets label different reduced exponents. For a fixed pair (A,B) the allowed shared sets are precisely the subsets of the remaining positions other than the full set, because the full set makes the OR mask all ones.

Define T_z by substituting U_i↦U_i+z^(2^i), holding exclusive factors fixed. This action is defined block by block on square-free polynomials in those variables; no reductions in X,Y are needed because substitution merely deletes shared positions. It preserves the permitted support and satisfies T_z T_w=T_(z+w). The [translated hyperbola formula](https://github.com/eliottcassidy2000/math/blob/f6eade4e13ac681af461b89e1bec730bd26b7928/research/project11-tame-hyperbola-mixed-defect-window.md) says exactly that the center polynomial at parameter z is (T_z−1)f. This makes explicit the coherence distinction from the atlas: composing shifts is exact, but the observations are complete only if their generators span the full parameter space.

For invariant binary f, cyclic Frobenius rotation of the bits takes the condition T_z f=f to T_(z²) f=f (equivalently square the point incidence identity and square both center coordinates). If the chosen parameter conjugates span the field, invariance under their translations implies invariance under every T_t. The earlier all-parameter theorem then says exactly that the mixed coefficients vanish, or equivalently deg f≤q−2.

## Necessity, with an explicit unseen witness

If the invariant span S of the parameters is proper, there is a nonzero binary relation Σ_(i∈I) z^(2^i)=0 valid on S, with I⊆{0,…,g−1}. For instance the characteristic polynomial of Frobenius acting on S has degree dim S<g and annihilates S. If I is the whole cycle, use f=Tr(XY): its hyperbola read is Tr(z), which vanishes on S. The same witness works whenever S has trace zero, including the only proper nonzero invariant span in F₄.

In the remaining case choose a position j outside I (so g≥3). Take the invariant orbit sum formed by one exclusive X bit at j and a single shared bit at i, for each i∈I, summing every simultaneous rotation. Explicitly the terms for shift r have exclusive index (j+r) mod g and shared index (i+r) mod g. These are distinct monomials because the unique exclusive bit pins the phase, and their OR uses just two positions, hence they are line-even. Their centered hyperbola polynomial is

    Σ_(r=0)^(g−1) s^(2^((j+r) mod g)) · (Σ_(i∈I) z^(2^i))^(2^r).

It vanishes for every chosen parameter, yet the polynomial is nonzero and mixed. This proves the necessity rather than merely showing that a trace-one mark can fail in the first window. Rotational normality of z and of z^(q/2) are equivalent, so the criterion agrees with the first-window convention.

## Exact register size

Write N_k(g)=(1/g) Σ_(d|g) φ(d) k^(g/d), the number of length-g necklaces on k symbols under rotation. A line-even invariant binary polynomial has one coefficient per necklace on the four bit states 00,10,01,11 that uses at least one 00. Its dimension is N₄−N₃. The degree-≤q−2 subspace has no 11 and still has a 00, so its dimension is N₃−N₂. The difference N₄−2N₃+N₂ is the exact mixed dimension; for g=5 this is 208−102+8=114. At one normal parameter the center evaluations span this entire dual space, so exactly 114 binary center reads can be selected, and fewer cannot determine every defect. These dimensions refer to arbitrary invariant binary functions, not to the smaller nonlinear family of retractions.

This is a finite incidence result. It does not construct an F32 degree-30 retraction or an integral descent map.

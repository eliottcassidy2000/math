# The Chowla energy test only needs long four-point lags

[Shannon's prefix-energy criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/fe6e26b03b625711cdd60431e5571048906e9f36/abstract-concepts/twin-chowla-root-pooled-quadratic-prefix-energy.md) turns the conditional twin-prime theorem into a positive quadratic estimate. Expand that energy before estimating it. The diagonal, the two collisions at lag ±2, and even **every lag of absolute value at most X/(log X)^10** then contribute negligibly, unconditionally and without cancellation of Liouville. The remaining open target is a signed, long-lag, four-point sum with an explicit CRT kernel.

Put P(n)=n(n+2), f(n)=λ(P(n)), Q=X^θ with 37/38<θ<1 fixed, and L=log(3X). All sites n,m below are odd with X<n,m≤2X. Let

    K_X(n,m)=(2X−max(n,m))/X,
    W_Q(n,m)=Σ_(q≤Q, q odd, q|gcd(P(n),P(m))) q.

The exact pooled energy in Shannon's criterion is

    E=Σ_(n,m) f(n)f(m) K_X(n,m) W_Q(n,m).

This follows simply by integrating the simultaneous visibility t≥max(n,m). It does not assume the signs are independent. For the energy summing individual named roots, use the same expression but restrict q further by q|n−m and by the named-root height cut if one is imposed.

## Pooled near-diagonal bound

Write h=m−n. For h≠0,±2 and q odd, the number ρ_h(q) of residue classes satisfying both polynomial-root conditions is zero unless q divides h(h−2)(h+2). More exactly, at an odd prime power p^a|q the local factor is two if p^a|h, one if p^a|h−2 or h+2, and zero otherwise. Indeed the four equalities arise by matching n or n+2 to m or m+2. The three integers h,h−2,h+2 are pairwise coprime at all odd primes. In particular for each q, summing ρ_h(q) over one complete period of h modulo q gives 4^ω(q). This also follows by first choosing each of the two roots for n and for m, and then setting h=m−n.

A modulus q contributes at most O((X+q)ρ_h(q)) to the absolute sum at lag h; this counts actual sites per root and multiplies by q, and uses K_X≤1. For integers with 0<|h|≤H and excluding the two collisions, the contribution is at most

    O(X Σ_(q≤Q) 4^ω(q) (H/q+1))
      = O(X H L^4 + X Q L^3).

Use 4^ω(q)≤τ_4(q) and the ordinary divisor-sum estimates. At h=0 there are 2^ω(q) roots, giving O(X Q L). At h=2, gcd(P(n),P(n+2))=n+2 for odd n; the one-root count gives O(XQ), likewise at h=−2. Thus H=floor(X/L^10) makes the entire omitted band o(X²/L^5), the required pooled scale.

For individual roots the condition q|h is stronger. For h≠0 there are at most 2^ω(q) classes, so the absolute sum across 0<|h|≤H is bounded by O(X H L²); restricting to balanced named roots only lowers it. The diagonal still costs O(X Q L). The same H therefore gives o(X²/L^6), the restricted test's scale.

## Exact remaining hypothesis

For the pooled approach it is sufficient, in addition to Dirichlet GRH, to prove the **one-sided** bound

    Σ_(|m−n|> X/L^10)
        λ(n)λ(n+2)λ(m)λ(m+2) K_X(n,m) W_Q(n,m)
      ≤ o(X²/L^5).

For example the stronger absolute bound is enough. Nonnegativity of the full energy explains why only an upper bound is needed after the near part is paid for. For long lags the four sites are always distinct. The CRT kernel is a named split of q among three offsets h,h−2,h+2; at primes assigned to h there are two orientations and at the other primes one. An unrestricted averaged four-point result that also averages away the two pinned gap-two edges would not give this statement.

## Archive routes

- [Four-point turnpike cards](https://github.com/eliottcassidy2000/math/blob/b3c0c86fda36deb1d574fafc4e3c4f1091afd2cd/07-reflections/four-point-turnpike-xor-gram-branch-language-and-harmonic-sidecars-codex-20260815.md) track the duplicated four-point distances before making a Gram read. Here the four sites have gaps 2,h−2,2, and the three named cross-offsets carry the CRT constraints.
- [Odd-prime flat-histogram collisions](https://github.com/eliottcassidy2000/math/blob/b3c0c86fda36deb1d574fafc4e3c4f1091afd2cd/research/odd_prime_seam_affine_flat_histogram_collision_20261213.md) separate a total histogram from which marked pairs survive. Here pooling root classes keeps crossed inverse channels h±2 that a same-root projection discards.
- [The Stern–Brocot +2 channel](https://github.com/eliottcassidy2000/math/blob/b3c0c86fda36deb1d574fafc4e3c4f1091afd2cd/05-knowledge/results/fermat_flip_stern_20261117/README.md) distinguishes a literal +2 marked continuation from unrelated count matches. The h=±2 collisions above really do merge two Liouville sites and are separately removed.

This sharpens which correlations the conditional proof needs. The long-lag estimate and the Hardy–Littlewood triangle bound remain open.

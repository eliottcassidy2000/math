# The twin-prime deficit from a prime-free, root-conditioned Chowla level

[The paired inverse cutoff](https://github.com/eliottcassidy2000/math/blob/554af7ca88a343aa1b0a099438553c9d9e0afefb/research/hardy-littlewood-inverse-paired-endpoint-frequency-gain.md) makes the surviving complementary divisors short enough to replace both signed divisor weights by a single **fixed-shift Liouville correlation in moving progressions**. This is a sufficient reduction to another open distribution problem. No ordinary prime Elliott–Halberstam assumption is made.

For odd q define

    M_q(X)=max_(r mod q: q|r(r+2)) max_(X≤t≤2X)
              |Σ_(X<n≤t, n odd, n≡r mod q) λ(n)λ(n+2)|.

**Marked Chowla level θ:** for every A>0 the sum of M_q(X) over odd q≤X^θ is O_A(X/log^A X). This asks only about the named polynomial-root residues (which are typically not reduced residues); it is a zero-centered two-point assertion, not equidistribution around an unspecified mean.

**Implication.** Dirichlet GRH and a marked Chowla level θ>37/38 imply the full Hardy–Littlewood twin-prime asymptotic, hence the subquadratic triangle deficit. Alternatively, if unshifted Möbius has progression levels arbitrarily close to one, a marked Chowla level θ>26/27 suffices without GRH, using [the all-aspect paired cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/f97f21520acdf6c7918439789bad11447157267c/research/twin-inverse-product-cutoff-from-mobius-distribution-level.md). Neither marked hypothesis is known. The method does not identify it with [Murty–Vatwani's shifted Möbius distribution on *prime-weighted* values](https://doi.org/10.1016/j.jnt.2017.05.011).

## Complementary divisor switch with the exact squarefree gate

Write P=n(n+2), n odd, for the [second von Mangoldt determinant sum](https://github.com/eliottcassidy2000/math/blob/1818afa771ead69e3c927bed929d6ea37a9ad0cf/research/hardy-littlewood-deficit-selberg-determinant-two-mobius-rays.md). The proved initial product cutoff clears d≤X^r with fixed slack, where r can approach 39/38 under GRH or 28/27 in the alternative. For d>X^r replace d by its complementary divisor l=P/d. The exact identity

    μ(d)=λ(d) μ²(d)=λ(n)λ(n+2) λ(l) μ²(P/l)

does **not** require assuming P itself squarefree. Retain the last squarefree gate; dropping it would change the result. Expanding it gives the remaining sum as

    Σ_l λ(l) log²(l) Σ_e μ(e)
       Σ_(X<n≤2X, n odd, P(n)>l X^r, l e²|P(n)) λ(n)λ(n+2).

Now l≪X^(2−r). Truncate e at z=(log X)^K, with K a sufficiently large fixed constant. A discarded term requires a square divisor e²|P(n) with e>z. Since n and n+2 are then coprime, at least one has a square divisor f² with f>sqrt(z). There are O(X/sqrt(z)+sqrt(X)) such n, counting by f. At any exceptional n the total absolute contribution of both divisor indices is at most O(τ(P(n))² log² X). The square moment of this envelope is O(X log^C X) for an absolute C: split τ(P)≤τ(n)τ(n+2), apply Cauchy–Schwarz and use standard fixed moments of the divisor function. A second Cauchy–Schwarz on the exceptional n then makes the truncated tail O_A(X/log^A X) by choosing K large enough.

## Pay for the short marked moduli

For fixed l,e with e≤z, q=l e² is at most O(X^(2−r) log^(2K) X), inside level θ with the specified slack. The inequality P(n)>l X^r places a lower cutoff on n, so the absolute value on each permitted residue class is at most 2M_q(X). Since q is odd, roots of n(n+2) modulo odd p^j are exactly 0 and −2. Hence the number of polynomial-root classes is at most τ(q). There are at most τ(q) pairs l,e with l e²=q. Bounding log²l by O(log²X) makes the remaining outer sum at most

    O(log²X) Σ_(q≤X^θ, q odd) τ(q)² M_q(X).

This weighted bound follows from the unweighted stated hypothesis: Cauchy–Schwarz bounds it by O(log² X) times (Σ M_q)^(1/2)(Σ τ(q)^4 M_q)^(1/2). Since θ<1 may be chosen, the trivial occupancy bound M_q≪X/q yields Σ τ(q)^4 M_q≪X log^16 X. Thus the remaining sum is o(X). Combined with the full small-divisor main term, this proves the conditional implication.

This reduction explicitly avoids three tempting losses of information: the squarefree gate belongs to P/l rather than P; absolute residues are the roots of the polynomial, not only units; and log-averaged Chowla on each *fixed* modulus does not imply a power level with maximal intervals.

## Archive transfers

- [Paley/Golay exterior parity](https://github.com/eliottcassidy2000/math/blob/1e87ffecafaacf2cec2f2f6a9857495da079fbf4/research/paley-golay-octad-exterior-parity-at-23-and-31.md) uses one exterior mark to distinguish internally identical cards. The squarefree gate is the analogous added mark here: the sign λ on its own does not equal μ.
- [Crossed prime filtrations at 45 and 63](https://github.com/eliottcassidy2000/math/blob/1e87ffecafaacf2cec2f2f6a9857495da079fbf4/research/circulant-mixed-prime-parity-zeta-mask-and-45-63-census.md) keep exact CRT packets. Here the potentially nonunit root classes and named shift labels must survive the CRT packaging.
- [Berggren tetrahedron and Rule 90](https://github.com/eliottcassidy2000/math/blob/1e87ffecafaacf2cec2f2f6a9857495da079fbf4/research/weil-berggren-tetrahedron-and-pentagon-rule90-gluing.md) has a common parallel displacement but distinct marked phases. The divisor complement is an exact switch here too, but its multiplicity gate must be read in the same frame.

This gives a conditional proof in terms of a **prime-free, fixed-shift** distribution problem. It does not prove that distribution problem or the unconditional Hardy–Littlewood bound.

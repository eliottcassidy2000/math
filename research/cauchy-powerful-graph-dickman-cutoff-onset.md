# The prime cutoff first costs a quadratic fraction on balanced shores

Apply [the Dickman face tilt](https://github.com/eliottcassidy2000/math/blob/17e04582e4ef3ece573b916a997d1e2e8cc93570/research/erdos-powerful-prime-truncation-dickman-face-tilt.md) to the square-only [complete and balanced bipartite graph tails](https://github.com/eliottcassidy2000/math/blob/0aa76e5309d5acf87ea0481d9321d3830bfe7551/research/cauchy-powerful-parts-complete-graph-and-bipartite-contrast.md) and the [unequal-shore case](https://github.com/eliottcassidy2000/math/blob/1da537be1ba4a92c325738e42102951126713021/research/cauchy-powerful-parts-unbalanced-bipartite-boundary-law.md). These fractions compare the leading constants, not individual large values. Set the prime cutoff Y=T^η, and write a=2η.

For the fixed graph limits the fractions of leading constant retained are

    K_m (m≥3):    ρ(1/(2a))^m
    K_(r,r):      ∫_0^1 ρ(u/a)^r ρ((1−u)/a)^r du
    K_(r,s), r<s: ρ(1/a)^r.

The formulas simply substitute the pinned, alternating, and one-sided optimal log allocations into the face weight. For the unequal shores the inactive larger shore remains discrete and unaltered in the limit, by the tilt theorem's fixed-inactive-value domination.

For K_m the full constant survives at η≥1/4. For either bipartite case it requires η≥1/2. Yet the *first loss* is different. For 1/2≤a≤1, on the balanced face the central interval 1−a≤u≤a is unpenalized; elsewhere exactly one shore is penalized. Since ρ(t)=1−log t for 1≤t≤2, the two bipartite fractions reduce to

    balanced:  2a−1 + 2 ∫_a^1 [1−log(u/a)]^r du;
    unbalanced: [1+log a]^r.

Writing δ=1−a↓0, the balanced fraction is 1−rδ²+O_r(δ³), while the unbalanced one is 1−rδ+O_r(δ²). Indeed the log penalty is O(δ) and is applied only to the two boundary arcs of total length 2δ; more exactly ∫_a^1 log(u/a)du=−log a−1+a=δ²/2+O(δ³). For the unbalanced graph the full active shore pays that penalty at every hit.

At η=1/4 the contrast at growing shore size r, taken **after** the fixed-graph natural-density and tail limits, is particularly sharp. K_m still pays no penalty. The balanced fraction is ∫_0^log 2 e^v(1−v)^r dv ∼1/r; substitute v=t/r and use dominated convergence. In contrast the unequal-shore fraction is exactly (1−log 2)^r. More generally for fixed 1/2<a<1, the balanced fraction is 2a−1+2a/r+o(1/r) by the same boundary integral, while the unbalanced one decays exponentially in r.

This distinguishes walls of the optimal log-share face (balanced) from a pinned endpoint (unbalanced). It does not assert a large-r uniform arithmetic tail or solve Erdős #367/#935.

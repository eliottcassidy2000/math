# The anisotropic staircase buys more Chapter 15 slope per prime

Combine the [shorter credit blocks](https://github.com/eliottcassidy2000/math/blob/b4a4ef481f385ae71d0db38716f5e44f5c342b88/research/riemann-bsd-shorten-block-prime-credit.md) with [Euler's anisotropic staircase](https://github.com/eliottcassidy2000/math/blob/072d956c0dfd803b8c34291515c4725b87fc2cae/research/euler-bsd-anisotropic-simplex-cut-optimal-height.md) and [Shannon's CRT height budget](https://github.com/eliottcassidy2000/math/blob/bb02162352b758675b06f3401c620f87f5ca02d9/research/shannon-bsd-prime-field-simplex-jet-index-and-auxiliary-height.md). This is a parameter optimization for the published [Lemma 15.7 test and (15.12) argument](https://github.com/openai/math/blob/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61648-L61791), conditional on the manuscript's transfer setup. It does not give a new point-realization or rank theorem.

Write y=n/20 for the required Φ_q-power per K, ρ for the precision per K, and a=49/50 for the kernel fraction. For a constant c>4y, choose block length M_q=ceil(cq). For each chosen prime set a monomial-ideal rule on the q- and Φ_q-exponents (u,v) of the auxiliary form of degree h:

    u/U_q + v/V_q ≥ 1,
    U_q=ceil(4hρ/M_q),   V_q=ceil(4hy/M_q).

An increase of y by an arbitrarily small fixed margin can handle strict rounding conventions. The leading coefficient calculations below are unchanged on taking the margin to zero. The degree cap V_q(q+1)≤h holds in the large-h limit for all sufficiently large q, since c>4y; discarding finitely many primes does not affect the divergence argument.

In the block, F is raised to M_qK/(2h). The weighted exponent sum is therefore at least M_qK/(2h). Any term with q-exponent <ceil(ρK) spends less than half of that weighted allowance in its q-coordinate; its Φ_q-exponent exceeds yK. The manuscript's existing local test charges a·ρ log(q) on each such block. The leading finite-prime slope credit per step is consequently (aρ/c)·log(q)/q.

The index at q is log(q) times (q+1)[U_qV_q+U_q+V_q−gcd(U_q,V_q)]/2. Coefficient pigeonholing and the power K/(2h) divide this by 2h(h+1). For a fixed finite prime set first let h grow. The leading archimedean coefficient is

    (4ρ y / c²) Σ_q log(q)/q .

The mismatch between (q+1)/M_q² and 1/(c²q) is O(q^(−2)), so across primes it only adds a bounded error to the divergence coefficient. The fixed cost of the pencil is unchanged.

## Exact optimum of this leading budget

Net credit per log(q)/q is ρ[a/c − 4y/c²], maximized at c=8y/a. This c satisfies the degree cap with strict room. The optimal leading coefficient is

    a²ρ/(16y) = 2401ρ/(2000n).

With the symmetric simplex, allowing the block length to vary as well, the corresponding budget is aρ/c − (ρ+y)²/c², whose unconstrained optimum is a²ρ²/[4(ρ+y)²]. Thus the improvement factor over even that unconstrained symmetric optimum is (ρ+y)²/(4ρy). A symmetric degree cap, if active, only weakens its comparison. At the source's inequality ρ<0.02n and y=0.05n, the anisotropic cut always saves a nonzero factor. This compares the leading divergent terms, not the final size or height of the rational points.

The rectangular observer spends separately on the two axes, the symmetric simplex adds unweighted orders, and the anisotropic cut spends according to their true exchange rate. Like the [Ferrers divisor index](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-floor-sum-divisor-complement-and-square-cube-seams.md), the slope saving comes from retaining the actual exponent profile rather than replacing it by a square. Nothing here replaces or independently verifies the common arithmetic comparison map.

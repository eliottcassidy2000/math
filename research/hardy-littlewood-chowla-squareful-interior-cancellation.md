# The complementary Chowla bank only sees two squared primes in its interior

This refines the [root-conditioned Chowla criterion](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md) and its [named-factor restriction](https://github.com/eliottcassidy2000/abstract-structures/blob/d8b4c9a6205147b32d07a945d1a483298a3fe554/research/twin-chowla-criterion-balanced-named-root-factors.md). In the interior, the squarefree gate is a Boolean finite difference of a quadratic. Moduli with three distinct squared primes disappear **exactly**, without any Liouville estimate. For the other interior moduli, a single full-block root-bundle sum suffices; no maximal interval or individual root estimate is needed there.

## The exact weight

Let X<n≤2X with n odd, write P=n(n+2), and retain the original determinant sum with divisors a|n and b|n+2 satisfying a,b>A, ab>D. Take A=X^(1/2−δ) and D=X^s, with s<39/38 and δ>0 fixed. The two cited reductions under Dirichlet GRH leave only this sector, up to o(X). Write u=n/a, v=(n+2)/b. Expand both factors of the exact squarefree gate μ²(a)μ²(b), and group the resulting square-divisor terms by q=(u e₀²)(v e₂²). A root r of r(r+2)=0 mod q determines the coprime factors q₀=gcd(q,r), q₂=gcd(q,r+2). For every prime p with p²|q, membership in e=e₀e₂ fixes its side uniquely. If S(q)={p:p²|q}, the coefficient of λ(n)λ(n+2) on this root is precisely

    λ(q) Σ_(E⊆S(q)) (−1)^|E| [log q−2 Σ_(p∈E)log p]²
                       · 1{ u<n/A, v<(n+2)/A, uv<P/D },

where u=q₀/e₀² and v=q₂/e₂². The sign λ(q) is independent of E because q/(uv) is a square. The formula is exact with the full gate, including for nonsquarefree n and n+2.

Call a root interior when

    q₀≤X/A,    q₂≤(X+2)/A,    q≤X(X+2)/D.

The inequalities in the coefficient are then satisfied for every E and every n in the block. Write L=log q. With zero, one, two or at least three members of S(q), the unsigned-by-λ(q) coefficient is respectively

    L²,   4 log p (L−log p),   8 log p log ℓ,   0.

This is just the mixed difference of the degree-two function L² with increments −2 log p. Thus the surviving bulk coefficients are positive before multiplication by λ(q), and depend on q alone, not on which root assigned a prime to which side. The operation resembles the [hidden mixed-direction sieve card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/signed-sieve-bipartite-covers.md): keep the individual marks through composition, add the signed subsets, and only then collapse to a scalar. Here the marks are the primes available to the squarefree gate, and the cancellation is exact by degree.

## Weaker sufficient Chowla input

Fix θ>37/38 with θ<1, choose 2−s<θ, and take κ>δ. For odd q define B_q to be the sum of λ(n)λ(n+2) over the full block X<n≤2X of odd n whose roots are interior (all such roots pooled *before* taking an absolute value). Define H_q to be the maximum of the absolute prefix correlation over the remaining roots with q₀,q₂≤X^(1/2+κ) and over endpoints X≤t≤2X. A maximum over no roots is zero. It suffices in addition to Dirichlet GRH that, for every J>0,

    Σ_(q≤X^θ odd, |S(q)|≤2) |B_q| + Σ_(q≤X^θ odd) H_q
      ≪_J X/log^J X.

Indeed, keep the e expansion complete on the interior so the cancellation is literal. Its support already obeys q≤X^θ and its contribution is bounded by O(log² X) times the first sum. On the noninterior part only, truncate e at log^K X; a discarded contribution requires a square divisor larger than log^K X in at least one of n,n+2 (equivalently, its square root is larger than log^(K/2) X). The exceptional set has size O(X/log^(K/2) X+sqrt X); the same fixed divisor-moment and Cauchy–Schwarz bound as in the cited criterion pays for it. For a surviving noninterior term each qᵢ is O(X^(1/2+δ) log^(2K) X), and q=O(X^(2−s) log^(2K) X). The three gates give one terminal interval in n for each subset. Sum its two endpoint bounds with at most τ(q)^3 multiplicity per q, and remove this weight with Cauchy–Schwarz, H_q≪X/q and fixed harmonic divisor moments. This leaves o(X). The retained hypotheses imply the complete twin asymptotic and hence the subquadratic triangle deficit, but the new Chowla condition is still open.

For clarity, the explicit region actually tested by H_q can be intersected with q₀≤3X^(1/2+δ)log^(2K) X, q₂≤3X^(1/2+δ)log^(2K) X, q≤5X^(2−s)log^(2K) X. The noninterior qualification means at least one of the three lower thresholds X/A, (X+2)/A, X(X+2)/D has been crossed. There is no claim that three squared primes vanish there: even with only the product gate active, a cutoff between q/9 and q for q=3²5²7² keeps every nonempty subset but excludes the empty subset. The weight is then −log²q rather than zero. The gate's order relative to summing the subsets is decisive.

## Root-summed log budget

The [single-log-budget estimate](https://github.com/eliottcassidy2000/math/blob/af1935a7a8427da12ba0196a4ded5bfb84a13006/research/hardy-littlewood-marked-chowla-single-log-budget.md) also combines with the interior cancellation. Replace H_q by the sum of the prefix maxima over the eligible boundary roots. It then suffices for the two sums together to be O(X/log^(2+ε) X) for any fixed ε>0. To see this, let W(q)=2^|S(q)|. For a particular named root there are at most W(q) expansions, and its prefix error M_(q,r) is O(X/q). For each fixed integer k≥2,

    Σ_(q≤X^θ) Σ_(eligible boundary r) W(q)^k M_(q,r)
      ≪ X Σ_(q≤X^θ) 2^ω(q) W(q)^k / q
      ≪_k X log² X.

The Euler factor differs from that for ζ(s)² only at prime-square order, since W(p)=1. Hölder therefore bounds the W-weighted first moment by O(X log^{−2−ε+(4+ε)/k} X). Choose k>(4+ε)/ε and absorb the quadratic log cost. On the interior there is no W loss at all: the scalar coefficients are O(log² X) and the root bundles are already pooled. This retains the 2+ε budget while removing every read on the three-square interior and every prefix maximum on the rest of the interior.

## Finite check

For odd n=77,79,…,151 and A∈{1,2,4,8}, D∈{1,3,13,61,229}, direct enumeration of a,b and independent enumeration of q|n(n+2), e²|q agreed to 10^−8 in all 760 cases. This checks the switch and its strict endpoints; the argument above, not that finite window, proves cancellation for arbitrarily many squared primes.

## Combining with the pooled complementary cutoff

The [pooled-octave route](https://github.com/eliottcassidy2000/math/blob/0ed88a4a1c6eb259a8298b856bc1dd7082f15d74/research/hardy-littlewood-pooled-octave-chowla-with-single-log-saving.md) avoids all prefix reads by cutting the complementary divisor l at scale L₀=X^(2−s) with a smooth multiplier ψ(l/L₀) equal to one on [0,1] and zero from 2 onward. In that route the same cancellation removes **every** modulus q≤L₀ with |S(q)|≥3: retain the full e expansion for q≤L₀, where ψ(q/(e²L₀))=1 for every squarefree e. For q>L₀ truncate e as in the original argument, which introduces the same o(X) error because the truncation affects only a subset of the discarded terms in the absolute divisor-moment bound. Thus at level θ>37/38, under Dirichlet GRH, it suffices to sum |C_q(X)| over q≤X^θ with either q>L₀ or |S(q)|≤2, and save log^(2+ε) for any fixed ε>0. Here C_q is the signed sum over **all** roots in the full octave. The moment estimate is unchanged because it is an absolute upper bound. This alternative does not use the short-named-factor restriction, and makes no claim of cancellation on the smoothed transition region.

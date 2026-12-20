# Both endpoint profiles require a square-root gap in every odd base

For a non-reflected shortest five-site antidiagonal tie, write h=(q−1)/2 and Δ=4h/3−s. The two endpoint profiles (bounded endpoint ±1) satisfy

    Δ ≳ sqrt(q)

with an absolute positive constant for large q. This upgrades the [cubic-root endpoint argument](https://github.com/eliottcassidy2000/math/blob/47f9066a7c1a7313f27d7f3539f96d2443915f9b/research/pascal-five-site-endpoint-cubic-edge-gap.md). Combined with the [central square sieve](https://github.com/eliottcassidy2000/math/blob/31b996a0e4ba97565dad16c306c9781cfb95b081/research/pascal-five-site-density-one-near-root-gap.md), it also gives a **near-square-root gap in all branches on density-one bases**: for fixed ε>0, at most O_ε(X^(1−ε) log X) odd bases in [X,2X] admit any non-reflected tie with Δ≤X^(1/2−ε). No factorization assumption on q is used.

## The second leading coefficient improves the scale of its own input

Reverse to place the bounded digit first, and use the previously proved sign/reflection operation to take a=1, changing the ledger by at most one. Use the [same exact offsets and polynomial](https://github.com/eliottcassidy2000/math/blob/47f9066a7c1a7313f27d7f3539f96d2443915f9b/research/pascal-five-site-endpoint-cubic-edge-gap.md):

    P=q/6, b=P+B, d=3P+D, e=3P+E,
    c=P+C, C=B+D−E−1,
    0=P³ L₃+P² L₂+P L₁+L₀.

Assume by contradiction Δ=o(sqrt q) along a sequence. The global upper bound on s−4h/3 means the same with |Δ|. The [quantitative endpoint profiles](https://github.com/eliottcassidy2000/math/blob/47e6e7f2e108beb690a82454fc82820fb9e6c096/research/euler-pascal-five-site-capacity-rigidity-profiles.md) give M:=1+max(|B|,|C|,|D|,|E|)=o(sqrt P). The coefficients have bounded denominators, L₀=4BCDE≠0 for odd q, and the raw bounds are L_j=O(M^(4−j)) for j=0,1,2,3. Dividing by P³ shows L₃→0, hence L₃=0 and E=9B−13.

Now, before trying to set the second coefficient equal to zero, **use its exact shape to bound B**. Substituting E gives

    L₂=108B²−972B+80D+1176.

The still-valid raw bound from the equation is

    |L₂| ≪ M³/P + M⁴/P² ≪ M.

Since |D|≤M, the displayed quadratic forces B²=O(M), hence both B and E are O(sqrt M), while C,D remain O(M). In the cubic coefficient L₁ its only potentially larger terms on these new scales are

    18BD²−2D²E = (18B−2E) D² = 26D².

Every other term of L₁ is O(M²) as well, using its exact expression in the linked endpoint note. Meanwhile L₀=O(M³). Substituting once more now gives

    |L₂| ≪ M²/P + M³/P² = o(1),

and forces L₂=0. The step uses the marked residual rather than substituting the initial crude degree bound at each order. It is the [atlas's same-frame precision principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) applied to sizes: the next coefficient improves the input cap for the preceding one.

## Close the two exact equations

With L₃=L₂=0, E=9B−13 and D=−(108B²−972B+1176)/80, as before. The remaining identity is P L₁+L₀=0. If B is bounded, its lattice gives finitely many offset tuples, and each tuple has L₀≠0 so cannot yield unbounded P. If |B|→∞ on a subsequence, the substituted L₁ has degree four with leading coefficient −29403/200 and L₀ has degree six with leading coefficient 6561/100. Thus P=Θ(B²) and |D|=Θ(B²), contradicting M=o(sqrt P). This proves that every endpoint sequence growing in q costs at least square-root scale.

For the density assertion, at M=X^(1/2−ε) the endpoint branch is empty for sufficiently large X. The central square sieve applies to all remaining subroot branches and gives O((M+1)sqrt X log X) exceptional bases. The [large-prime-factor bound](https://github.com/eliottcassidy2000/math/blob/ff2ebed82712e4e96d78a7dc98cb8486b9a6e3dd/research/euler-pascal-five-site-largest-prime-gap.md) remains useful pointwise on the central branches; the new endpoint estimate also holds for smooth bases. This concerns formal Pascal carry words, not consecutive prime gaps.

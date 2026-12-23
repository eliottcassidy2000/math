# Exact composite-basis Fourier envelope and mod-6 equality rigidity

**PROVED, finite additive geometry.** Read [crypto-notes 213, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000213-additive-basis-conjecture-proof/README.md). The source proves a constant basis count for prime powers and explicitly leaves arbitrary bases modulo 6 open. We give a logarithmic, dimension-dependent composite bound with an exact sharp Fourier envelope and classify its mod-6 equality cases. This does not settle the fixed-count composite problem.

Let G=(Z/q)^n for any integer q≥2, with m full bases B_j over Z/q, keeping distinct occurrences. Choose each vector independently with probability 1/2 and let X be its subset sum, μ its distribution. For u∈G define normalized character expectation μhat(u)=E exp(2πi u·X/q). Put
    a_q(t)=|cos(πt/q)|, S_q(m)=Σ_(t=0)^(q−1) a_q(t)^m.

Then the exact maximum over all ordered basis banks is

    Σ_(u≠0) |μhat(u)| ≤ S_q(m)^n−1,

with equality attained by repeatedly using one basis. The relative counting error at any named target is at most that expression. Thus all targets are attained whenever S_q(m)^n<2; if the bound is ε<1, each target has between (1−ε)2^(mn)/q^n and (1+ε)2^(mn)/q^n labeled representations.

Proof: each basis contributes product_i a_q((u B_j)_i). Apply Hölder to the m factors, restricted to u≠0. The map u→uB_j permutes the nonzero module rows even when q composite (B_j invertible). Each m-th-power sum is therefore S_q(m)^n−1. Repeated bases attain Hölder equality. Fourier inversion gives the stated named error. This is a distributional bound, not a lower bound on the number of bases needed for coverage.

For q=6, S_6(m)=1+2·2^(−m)+2·(sqrt(3)/2)^m. In particular

    m > log(4n/log 2)/log(2/sqrt(3))

suffices for arbitrary bases modulo 6, since S_6(m)^n≤exp(4n(sqrt(3)/2)^m)<2. It grows logarithmically, not the constant sought.

## Exact equality classification at modulus 6

For q=6 and m≥2, equality in the nontrivial Fourier envelope holds iff every basis is the first one after permuting/signing its columns. Normalize first basis to identity by the same invertible coordinate transformation. Hölder equality, and equality of the m-th-power sums, imply that for every basis its nonnegative product profile ∏ a_6((uB)_i) equals ∏ a_6(u_i) at every u≠0.

Take u even, i.e. mod-2 component zero. Its product is 2^(−wt(u mod3)), so B mod3 must preserve Hamming weight. Applying to the standard basis shows it is a signed permutation. Permute/sign the columns of B to make B mod3 identity; this does not change the profile. Now choose u with **both** CRT components equal to e_i (mod2 and mod3). The reference product is sqrt(3)/2, nonzero. After multiplication by B, the mod3 component remains e_i. Any mod2 one outside i would give residue3 and hence a zero product. Since B mod2 is invertible, its i-th row must therefore equal e_i. This holds for every i, so B mod2 identity as well; CRT gives B identity mod6. Conversely signed permutations preserve the product coordinatewise and attain equality. No accident with the separate CRT marginals is enough: the mixed character condition synchronizes the actual signed permutations.

Exact check: all 288 invertible 2×2 matrices mod6, all 36 characters, products compared symbolically using zero status and counts of factors 1/2 and sqrt(3)/2. Exactly eight preserve the profile, precisely the signed permutation group.

## Archive and peer

* [Composite shared-frame CRT bridge](kaczynski-composite-subset-sums-projective-frame-crt-bridge.md): constant bounds require a genuine aligned-projective condition; our arbitrary bases have only logarithmic sufficiency. Equality of the Fourier envelope forces a much stronger simultaneous signed alignment at modulus6.
* [Diagonal circuit additive fibers](nemenyi-crypto-note-213-diagonal-circuit-additive-fibers.md): their min/max actual coefficient representations separate coverage from distribution. Our relative error bound is sufficient, not an exact coverage threshold.
* [Simultaneous matroid potential exponents](hardy-crypto-200-martingale-address-matroid-exponents.md): Hölder on actual shared-coordinate products controls otherwise different bases without asserting independence across CRT projections.
* Peer [global square-margin theorem](https://github.com/eliottcassidy2000/math/commit/8644cc40300404710d1a9dba1be9eda6fafb6407): exact coverage for that special network chart is sharper than generic Fourier sufficiency. No transfer to arbitrary composite-module bases is implied.

No proof of constant-count arbitrary bases mod6, full flow conjecture, or Collatz.
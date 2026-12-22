# Wild reciprocal Smith plateaus persist when rank grows with length

[Riemann's paired-primary transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1797949108679599) gives the fixed-rank parity transition. The following quantitative statement is uniform over all ranks m≥1 and lengths P≥1, so there is no additional high-rank phase. Fix the residue size q. This is a census of submodules in a paired residue block, not integral boundary lifts.

Write a_1≥⋯≥a_P (with a_(P+1)=0) for the column lengths of a uniformly chosen submodule of (F_q[t]/t^P)^m. Let J be the integer maximizers of a(m−a): {m/2} for even m, or {r,r+1} for m=2r+1. Put D=Σ_i dist(a_i,J)^2. Then E[q^(D/2)]≤C(q), uniformly in m and P. In particular the number and squared distance of the noncentral ranks are exponentially tight as both parameters grow. For odd m the integer clock H=#{i:a_i≥r+1} satisfies

    TV(Law(H), Uniform{0,…,P}) ≤ C(q)/(P+1).

Thus the delocalized transition persists even if m grows arbitrarily fast with P. The free fraction is uniformly bounded above and below by positive q-dependent constants for even m, and by positive q-dependent multiples of 1/(P+1) for odd m.

## Product bound

The transfer weight from a to b≤a is q^[a(m−a)] times
    c(a,b)=∏_(j=1)^(a−b) [(1−q^(-(m−a+j)))/(1−q^(-j))].
In particular c(a,a)=1 and all strict factors lie in [1,C0], C0=∏_(j≥1)(1−q^(-j))^(-1). Normalize path weights by q^[P floor(m²/4)]. A strictly visited noncentral level at distance d pays at most C0 q^(-d² ℓ), where ℓ≥1 is its dwell length: the deficit is d² in even rank and d(d+1) in odd rank. There are at most two levels at any distance, and monotonicity fixes the visit order given the levels and dwell times. After multiplying by q^(D/2), sum each optional off-center level by 1+C0 Σ_(ℓ≥1)q^(-d²ℓ/2). The square of the product over d≥1 converges, independently of m. Central transitions cost at most C0²; there is one allocation for a single center, at most P+1 for two centers. This yields the desired upper bound on the tilted total. The untilted total is at least 1 for even m or P+1 for odd m, by taking all-center paths and using c≥1.

For odd m the normalized weight of paths missing at least one center is at most a q-dependent constant by the same product argument, as one center gives no allocation factor. Thus these paths have probability O_q(1/P). Conditional on visiting both centers and on all noncentral dwell lengths, the central allocations are exactly uniform over all positive splits of the remaining time. If L is the number of noncentral sites, the resulting H ranges uniformly over a consecutive interval missing at most L+2 sites in {0,…,P}. Its TV from the full uniform is at most (L+2)/(P+1); E L≤E D=O_q(1).

Free submodules correspond exactly to constant paths; those at central ranks provide normalized mass ≥1. The normalized mass of all constant paths is at most C0 times the summable series Σ_a q^(-dist(a,J)^2 P), with a factor two for the two sides. Comparing with the preceding upper and lower total bounds gives the uniform free fractions.

## Archive splices

- [Wild twin-return Smith parity tails](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/ramanujan_wild_twin_smith_haar_full_law_and_parity_tail_20261212.md) keeps the parity-dependent excess law in a different Haar model.
- [All-depth Gilbreath renewal and concentration](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/gilbreath_uniform_chamber_all_depth_rank_defect_renewal_and_concentration_20261215.md) separates repeated threshold names from the generic defect; here each rank can be visited only once before its dwell.
- [June partition functions and infinite-game recursion](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/07-reflections/partition-functions-everywhere-and-the-infinite-game-recursion-s599.md) suggests the convergent optional-component product that keeps the bound uniform.

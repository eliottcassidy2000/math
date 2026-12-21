# Multiplicity tail for attainable e=2 completion rungs

Use the [ruler running-maximum formula](https://github.com/eliottcassidy2000/math/blob/66aba311e0022e1b595d975b058835e63b497699/research/riemann-e2-completion-collision-ruler-plateau.md): the first complete rung of height T is 3+M(T), where M(T)=max_(1≤n≤T)(n+v₂(n)). Let ρ_d be the natural density, among **all integer rung labels**, of first-completion rungs having at least d distinct seed heights. For d≥2 put u=M(d−1). Then

    ρ_d = ∑_(s≥u) μ_s,
    2^(−u) − 2^(−u−2^u) − 2^(1−u−2^(u+1)) ≤ ρ_d
    ρ_d ≤ 2^(−u) − 2^(−u−2^u).

Here μ_s is the density of strict record starts having v₂(n)=s. An exact convergent prescription for μ_s is below. Thus normalizing by the [attainable-rung density](https://github.com/eliottcassidy2000/math/blob/2900b5ffd655bba5a7d7ca2861434f8dc1504f03/research/nemenyi-e2-attainable-completion-density-and-sharp-discrepancy.md) gives the distribution tail *among attainable rungs*. This is not the fraction of seeds with a given completion delay. In particular every attainable rung eventually has even multiplicity at least two: odd record positions other than 1 are excluded by their even predecessor, so consecutive record starts are even.

## Exact residue recipe

For n of valuation s a previous n−j≥1 blocks a strict record when v₂(n−j)≥s+j. This is impossible unless v₂(j)=s: differing valuations would give v₂(n−j)=min(v₂(n),v₂(j))≤s. For each positive j with v₂(j)=s, the bad progression is
    n ≡ j mod 2^(s+j),  n≥j+2^(s+j).
Keep j only when no earlier eligible h has j≡h mod 2^(s+h). The unrestricted classes are nested or disjoint, hence
    μ_s = 2^(−s−1) − ∑_(retained j) 2^(−s−j).
For finite j the lower bound of a progression deletes only finitely many points. Uniformly in a cutoff X, a progression contributes at most X/2^(s+j) bad points, using the positive-multiple condition. This allows passage to the infinite sum. The first retained j=2^s gives the main subtraction. The remaining terms are bounded by the geometric tail starting at j=3·2^s. For reference μ₁≈0.117156862745 and μ₂≈0.109313725490; truncating the inner series at j=500 gives error at most 2^(−s−500).

For a record of valuation s, the cited plateau law gives length min{i≥1:i+v₂(i)>s}. Requiring length at least d is equivalent to s≥M(d−1). Summing μ_s over these valuations is legitimate since the total frequency of valuations ≥v is at most 2^(−v) up to cutoff. Record labels differ from their start positions by O(log X) at scale X, hence the densities of selected labels and selected positions agree. Summing the main 2^(−s−1) gives 2^(−u). The first excluded progression at s=u contributes 2^(−u−2^u); all higher-s exclusions and all other progressions at s=u have combined weight at most 2^(1−u−2^(u+1)), by the geometric tails. This proves the stated bounds.

[The extra-delay density](https://github.com/eliottcassidy2000/math/blob/8c628918291c5f8b958056893fda3a3f4a4f5609/research/weil-e2-completion-delay-density.md) uses forward coverage by nested progressions. Here it is a backward first-hit obstruction. The [Recamán landing-gate](https://github.com/eliottcassidy2000/math/blob/7e4f9042724bbe58b1b9ec804dba9af02db7378f/research/weil-recaman-normalizer-sharp-sparse-generator-seams.md) similarly distinguishes a named record from scalar occupancy. Compared with the [split ternary timing collisions](https://github.com/eliottcassidy2000/math/blob/ba2a2117e3e7505b00b3e81f2c3499a7e1ea83f0/research/euclid-split-ternary-terminal-fingerprint-and-timing-collisions.md), multiplicities here are unbounded but their tail can be much smaller than the density of delayed seed heights.

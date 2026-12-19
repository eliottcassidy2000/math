# A spanning pseudoforest gives an exact many-factor positivity penalty

The [one-factor](https://github.com/eliottcassidy2000/math/blob/a0630e88a6ba38cd8a16ee9f21e2888393ab21ab/research/cauchy-marked-tower-four-modulus-phase-reset-obstruction.md#in-fact-four-moduli-can-have-any-prescribed-positive-overhead) and [two-factor](https://github.com/eliottcassidy2000/math/blob/59a248fe7546aca97d302d42b0eec8025a2801f4/research/weil-four-phase-resets-unbounded-k4-positivity-penalty.md) positivity gaps extend to arbitrary finite simple graphs with a specified spanning subgraph whose every component has exactly one cycle.

Let G=(V,E), and partition E=B⊔T, with (V,T) such a spanning subgraph. Thus |B|=|E|−|V|. Give the edges pairwise coprime integer labels a_e≥2, and give vertex v modulus M_v=∏_(e incident to v) a_e. Assume every label on T exceeds P=∏_(e∈B) a_e (empty product one). Write [a]=1+z+…+z^(a−1). Then the shortest nonnegative sampling profile for all separate vertex-modulus marginals has **exact positivity penalty**

    Σ_(e∈B) (a_e−1)

over the root-count span. Its unique optimal multiplier, up to scalar, is ∏_(e∈B)[a_e]. This includes arbitrarily many forced geometric factors on a connected graph: take a cycle with any set of chords, give the chords small labels, and use large labels on the cycle.

## Why the root polynomial and multiplier are exact

Distinct vertices share at most one label, and no label occurs at three vertices. Pairwise coprimality of the labels means every nontrivial common root of two vertex geometric sums has order dividing their shared edge label. Thus their least common multiple is

    C(z)= ∏_(v∈V) [M_v] / ∏_(e∈E) [a_e].

Orient the unique cycle in each T-component cyclically and all the attached tree edges away from the cycle. Every vertex has exactly one incoming edge in T. Its label divides that vertex's modulus, making [M_v]/[a_in] a nonnegative geometric sum. Therefore C(z)S(z) is nonnegative for S(z)=∏_(e∈B)[a_e].

For the reverse bound, every M_v is greater than P because it includes that incoming T-label. Consequently the initial coefficients through degree P agree with those of

    C(z) ≡ (1−z)^|B| / ∏_(e∈B)(1−z^(a_e)) = 1/S(z)   mod z^(P+1).

Take any candidate multiplier H of degree at most deg S. Divide H by S, writing H/S=c+R/S with deg R<deg S. Because the B-labels are pairwise coprime, S divides [P]. Hence R/S = N(z)/(1−z^P), where N=(1−z)R[P]/S has degree ≤P−1 and N(1)=0. Its coefficients are periodic with period P and have sum zero. The constant c does not affect degrees 1 through P, where all coefficients of CH must be nonnegative. That entire period must vanish, implying R=0. A nonzero multiplier thus has degree at least deg S, and at equality is a scalar multiple of S. This proof needs the large labels only above P, with no extra additive margin.

The [fractional-fiber equivalence](https://github.com/eliottcassidy2000/math/blob/543b1e948cb8e9aee989ccd1efacb4e7699df8b9/research/marked-tower-two-modulus-optimal-phase-reset.md#five-simultaneous-marginals-positivity-can-cost-an-extra-interval) then converts the polynomial degree to exact support span. At minimal span, almost every fractional fiber has the same degree and the same multiplier ratios, which gives uniqueness of the normalized profile up to translation. The large phase scale is a positivity issue for sampling, not an obstruction to joint congruence in the underlying tower.

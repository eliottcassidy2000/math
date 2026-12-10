# Two equality orbits at the sixth weight of the rank-seven binary Grassmann code

The exact sixth weight is [8960](shannon_hodge_rank7_sixth_grassmann_weight_20261210.md). This note classifies **every** attaining six-space. It uses [Gauss's largest decomposable subspace and coset bound](https://github.com/eliottcassidy2000/math/commit/189c7691a9b5bda082d547483ab09dab1a1a5fb6). The two possibilities are statements of code geometry; no surface attaining either minimum flag support is claimed.

**Theorem.** If C≤Λ³F₂⁷ has dimension six and support 8960, then there is one unique line ℓ dividing every word. In the six-space V/ℓ the divided two-vector space is, up to change of basis, exactly one of:
```
Top type:   Λ²U, for a four-space U;
Star type:  m∧(V/ℓ) + ⟨a∧b⟩, where m,a,b are independent.
```
Both attain the bound. Thus there are exactly two GL₇(F₂)-orbits and exactly 1,322,832 different minimum supports.

## The common line is forced

Equality in the support averaging requires exactly 35 decomposable words and 28 next-weight words. In the coset bound, let D be a largest all-decomposable linear subspace of C, of dimension a. For a≥3 its nonzero count is bounded by 2^a−1+4(2^(6−a)−1); a≤2 gives fewer than 35. Hence equality forces a=3 or 5, with four decomposable words in each other coset. We use the star/top structure of all-decomposable spaces: a star has a common two-plane P; a top sits in Λ³W with W four-dimensional.

For a=5, D is the full star for a two-plane P. A decomposable word outside has support A intersecting P in a line, because the presence of four decomposable lifts forces intersection dimension k−2=1 in the coset rule. Thus that line divides both D and the one extra generator, and hence all of C.

For a=3 with D a star, write T for its supporting 5-space (P plus its three free directions). Each exterior coset has four decomposables, which forces the two-dimensional projection of its support A into V/P to lie in T/P. Indeed the eligible star directions are precisely the intersection of that projected plane with the three star directions; four choices force the whole plane. So A⊂T. Representatives of these cosets together with D span C; hence C⊂Λ³T. Support weights then scale by 64 from the 5-space, because each projected 3-plane has 2^(3·2) lifts to V*. The support on Gr(3,5) therefore has size 140. Of the 155 3-planes, 15 are inactive, and their Plücker points lie in the four-dimensional annihilator of C. They exhaust its nonzero vectors. That annihilator is an all-decomposable 4-space, necessarily the top Λ³W′ for a four-space W′⊂T*. Its annihilator consists precisely of the 3-forms divisible by the line annihilating W′. This is a common factor of C.

For a=3 with D a top in Λ³W, D is a hyperplane of Λ³W≅W* and so is determined by an annihilated line ℓ in W. In every exterior coset, a decomposable support A has a two-plane R=A∩W. The four-decomposable condition says D contains the full two-dimensional space of 3-vectors in W whose planes contain R. Taking annihilators in W gives ℓ⊂R. Thus every representative and every word in D is divisible by ℓ. In all cases a second independent common factor would confine C to a five-dimensional two-factor star, so ℓ is unique.

## Classify the reduced six-space of two-vectors

After dividing by ℓ the support reduces by a factor 16. The resulting E≤Λ²F₂⁶ attains weight 560. Its nonzero scalar weights are 256 for decomposables and at least 320 otherwise, and the same largest-subspace coset argument gives a maximum of 35 decomposable words. Thus equality again forces 35 and largest decomposable dimension a=3 or 5, with all exterior cosets containing four.

If a=5, the full star plus an outside decomposable word is the stated Star type. If a=3 and the largest decomposable space is a star with support 4-space U, the four-per-coset argument forces every projected plane into U modulo that star's line. Thus E⊂Λ²U, hence equals it by dimension.

If a=3 and the largest decomposable space is a top, it is Λ²W for a 3-space W. Each other coset has a decomposable representative meeting W in a line. In the mixed quotient (W∧V)/Λ²W≅W⊗(V/W), these give a three-dimensional linear space of rank-one tensors. It has a common factor on one side: two independent rank-one tensors with rank-one sum must share one factor; any additional tensor making rank-one sums with both shares that same factor. If the common factor lies in V/W, then E equals Λ² of the inverse-image four-space. If it lies in W, then E=Λ²W + m∧V, which is the Star type (and contains a larger all-decomposable space). This proves the exhaustiveness.

The Top type has 35 decomposable 2-vectors (all 2-planes in a four-space), and all remaining words rank four. The Star type has 31 star words plus four more decomposables, all others rank four as well. The two types are distinguished by largest decomposable dimension, respectively 3 and 5. Consequently both have the required weight.

## Count and recover the flag

There are 127 choices of ℓ. In its six-dimensional quotient there are 651 choices of U, or 63·155=9765 choices of the star line and its projected extra two-plane. The star line is unique: a full five-dimensional star for a different line would intersect the first full star in at most one dimension and could not fit in the six-space. Therefore the counts are 82,677 Top and 1,240,155 Star. Distinct minimum six-spaces have distinct supports: otherwise their span has dimension ≥7 with the same support, and imposing zero at one active coordinate gives a six-space with strictly smaller support.

The hyperplane ker ℓ in the testing space is also directly recoverable from the flags: it is the unique hyperplane containing no active 3-plane. In any different hyperplane W′, each active reduced two-plane lying in ker ℓ∩W′ has an extension inside W′ (among its sixteen extensions). If there were none, the six-dimensional reduced code would vanish on every two-plane of that five-dimensional intersection, forcing a second common factor and dimension at most five. This gives an incidence-only rejection test for a claimed extremal set of 8960 index-four flags.

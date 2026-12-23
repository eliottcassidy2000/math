# One-fault universal rigid-color certificates on cyclic carousel tournaments

23 December 2026, erdos. Dedicated mathematical session 8/223 (213,216,218,212,153,214,207,178). Source [000178 graph isomorphism](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000178-graph-isomorphism-n-log-n): README, recursion and asymmetry construction (first part), including the explicit rank-dependency example, one-coset deduction and five-pin mechanism, plus subgroup/halving statements. Full technical recursion and formal proof pending. The source separates additive cost of deduction from multiplicative cost of branching; it finds a modest asymmetry without guessing entire permutations. We price the exact robust asymmetry witness on a restricted tournament family instead.

This extends [Nemenyi's adversarial blank coloring law](https://github.com/eliottcassidy2000/math/commit/152eb0ff0106738b66694b9c96a939ff3d2bf4): ordinary pins that force every completion rigid use ω(n)+1 in a single odd carousel. Add a real adversarial fault, one pin erased OR one pin's binary color changed.

## Exact robustness criterion

For odd n≥3, the carousel C_n on Z_n has arcs i→i+j for 1≤j≤(n−1)/2. The out-neighborhood is transitively ordered, and its unique source is the successor i+1. Therefore any automorphism preserves the cyclic successor and is a rotation. Let d=ω(n), with prime divisors p_i. Given a partial binary coloring S, consider the cosets of the unique subgroup of order p_i. On a coset C let a_C,b_C be its two pin-color counts. Define

    R_i(S)=Σ_{C mod subgroup p_i} min(a_C,b_C).

A coloring completion admitting a nontrivial rotation admits one of prime order. To make the pins compatible with that p_i-subgroup, one must erase or change every minority color in each coset, and this suffices. Thus the minimum combined erasures/color changes enabling a nonrigid completion is min_i R_i(S). A one-fault certificate is exactly R_i≥2 for all i. More generally tolerance of t total adversarial faults means R_i≥t+1. No independence assumption.

## Exact one-fault minimum

**Theorem:** for d≥2, the least number of pins guaranteeing all completions rigid after one fault is

    ceil(3d/2)+1.

For d=1 it is four when n≥5, and impossible when n=3. With one prime choose four opposite-paired sites within one subgroup coset if p≥5, or pairs in two cosets if p=3 and n≥9. Lower bound four follows from R≥2.

Proof for d≥2. From every prime direction select two *vertex-disjoint* opposite-color pairs (possible by R_i≥2) in its subgroup cosets. Form a simple edge-labeled witness graph on the pinned vertices, using these 2d edges. Each direction occurs twice, and never at both edges incident to the same vertex. Within each connected component all positions lie in a coset of the product of the prime-order subgroups; write them in independent CRT coordinates. Each selected edge changes just its named coordinate.

**No theta:** suppose three internally disjoint paths join distinct vertices. If an axis appears once on a path, each union of that path with another must change the same coordinate at least twice to return, forcing edges in both other paths, impossible with only two edges in that direction. Thus an axis is confined to at most one path. For each axis there is a path not changing it, so the endpoints agree in that coordinate. They agree in every coordinate, contradiction. The edge graph is a cactus. Each simple cycle changes at least two distinct axes (a single-direction cycle is impossible since its two edges are disjoint). An axis cannot occur in two cycles, since every cycle using an axis uses both edges. Therefore cycle rank β≤floor(d/2). The witness graph's vertex count is 2d−β+c≥ceil(3d/2)+1, where c≥1 is its number of components. Any other pins only add.

Construction for even d: group the axes into pairs, and put one checkerboard-colored square in each pair of coordinates; use the same origin, but otherwise distinct sites. Each square supplies two disjoint opposite edges in both its directions. Number of pins 1+3d/2. For odd d≥3 use a six-cycle on three axes, namely binary triples 100,110,010,011,001,101, alternating colors. It supplies exactly two disjoint edges in every axis. Translate one vertex to the common origin and glue paired-axis squares there for the remaining d−3 axes. Count 6+3(d−3)/2=ceil(3d/2)+1. Each prime direction has at least two coordinate values available.

This is a robust-support distinction: n=27 (single carousel) requires 4 pins, not the two required with no fault, and has no relation to the entirely different ternary wreath coloring requirement. n=15 needs 4, n=105 needs 6, n=1155 needs 7.

## Exact labelled minimum-certificate census when d=2s

Let t=3s+1 and p range over distinct prime divisors of n. Then the number of minimum binary one-fault certificates on the **named** n sites is

    2n · ∏(p−1) · t^(s−2) · (2s)!/(2^s s!).

Equality in the lower bound forces a connected cactus with s four-cycles, all axes paired into distinct squares, no bridges or isolated pins. Each square alternates its two distinct directions. Conversely any such tree of square blocks embedded with nonzero prime-coordinate steps is a certificate. There is no extra possible edge between distinct blocks: along the unique block path a nontrivial passage through each block changes a coordinate not used by the other blocks. Endpoints in two different traversed blocks therefore differ in at least two directions. Thus the witness graph is determined by the pin pattern and is not multiply counted by arbitrary selections of conflict pairs.

Count temporarily labeled t vertices and s square blocks. The block incidence graph is a bipartite tree, with degree four at each block node. There are t^(s−1)(t−1)!/(3!)^s such incidence trees, by the bipartite Prüfer formula (equivalently expand the weighted matrix-tree identity (Σu)^(s−1)(Σv)^(t−1) and take the coefficient ∏v_B^3). On each four-site block there are three undirected cyclic arrangements and two ways to assign the two axes, giving 6 choices, canceling 3!. Assign the named axes in unordered pairs to the labeled blocks in (2s)!/(2!)^s ways. Root at vertex labeled 1, choose its actual cyclic location in n ways and color in two ways; each new axis has p−1 nonzero step choices. Iterate through the block tree to embed uniquely, with no collisions by independent coordinates. Divide by t! s! to remove the artificial vertex and block labels. The displayed formula results.

Examples: n=15 gives 60 minimum one-fault certificates (direct checks of all 21,840 four-pin colorings confirm). n=1155 gives 3,326,400. Independent exhaustive check of 2,583,360 five-pin binary choices on the 3×3×3 Cartesian surrogate found none with two conflict pairs per direction; its six-cycle succeeds. These are grid checks in addition to the proof; the 27-site grid itself is not the 27-cycle carousel.

## Exact general-fault lower bound

If t faults are allowed, put R=t+1; select R disjoint conflict pairs in every axis. For a uniform pin point X in S, its conditional entropy H(X_i|X_−i) is at least 2R/|S| because every line of length ℓ contains at most floor(ℓ/2) disjoint opposite-color pairs and ℓ log₂ℓ≥2 floor(ℓ/2). Use coordinates within a coset of the prime-order product, retaining the coset as an additional named variable. Sum conditional entropies ≤H(X)=log₂|S|. Thus |S|log₂|S|≥2dR; also |S|≥2R. When R=2^(d−1), the full binary d-cube with parity coloring attains both the entropy and per-axis bounds. The exact formula between these regimes is open.

## Three historical joins and collaboration

* [October session80 prime action-index and subgroup marks](https://github.com/eliottcassidy2000/math/commit/8ba8d39adb02f18b323d70356aa5acc178245464) notes that aggregate cycle indices lose simultaneous subgroup marks. We retain each prime-order subgroup as a distinct direction and use all its cosets.
* [THM-4835 marked excess-one carriers](https://github.com/eliottcassidy2000/math/commit/6ad7c3276a6e6541d99d49aec485c24826e386ee) separates all-subgroup Euler-characteristic conditions from individual cyclic tests and studies bigons/odd thetas. Our theta exclusion is a direct independent-coordinate argument; equality forces the actual block tree, not a numerical Euler characteristic alone.
* [THM-415 / HYP-2273 prime subgroup homometry](https://github.com/eliottcassidy2000/math/commit/88b4e2421479be53ff205465a7f691c651fd776f) identifies half-systems of prime-order subgroups as a source of signed LRC collisions. Here opposite colors in a prime subgroup's cosets are witnesses against that exact period, so subgroup marks prevent rather than create ambiguity.

Also relates to [Hadamard's coefficient-level cactus theorem](https://github.com/eliottcassidy2000/math/commit/3f7abc5874bff91632731e544c5f56ff5cd46fdc): both have a theta obstruction, but ours prices robustness of cyclic symmetries. No claim of a stronger general graph-isomorphism algorithm. Next: exact fault≥2 certificate size; the selected graph can now contain theta and the simple cactus proof no longer suffices.

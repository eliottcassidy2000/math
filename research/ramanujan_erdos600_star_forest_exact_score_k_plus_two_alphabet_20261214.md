# Exact-score hardness with k+2 physical sizes on a star forest

The [linear-alphabet hardness proof](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/research/erdos600_exact_score_fiber_alphabet_w1_hard_linear_clique_reduction_20261214.md) uses 3k+7 actual fiber sizes for Multicolored k-Clique. **The same parsimonious reduction can be made with k+2 sizes** and F(k)·N^O(1) compact description length. More generally, for every fixed integer b≥1, it uses at most ceil(k/b)+2 sizes with F(k)·N^O(b) description length. The eligible graph remains a disjoint union of stars and isolated sites. This does not make the reduction sublinear in k at a fixed input exponent, and it concerns an exact score, not the unrestricted extremal gap.

## Bundle constraints locally, not across unboundedly many colors

Use the candidate vertex and edge variables and the signed deficits of the earlier reduction. For each color, use four equations: exactly one vertex deficit, total incident edge deficit k−1, and matching first and second endpoint moments. The latter certify zero nonnegative variance around the unique chosen endpoint. The separate base-3 pair equation then demands one selected edge in each color pair, without carrying because each pair has at most one compatible edge. This gives the same bijection with cliques; all signed variables together have the fixed sum Q=M−k−binom(k,2), where M counts candidates. If Q<0 no legal clique is possible and one may return a fixed NO instance.

Each individual discrepancy (left side minus target in signs) is bounded in absolute value by F(k)N^O(1) for every candidate assignment, not just valid ones. Choose a single larger radix C. A bundle of at most 4b+1 equations can be replaced by their sum weighted by 1,C,C²,…, since reducing the resulting zero discrepancy modulo C forces the first one to vanish, and then induction applies to the rest. Group at most b colors together; put the single pair equation in any one bundle. For d=ceil(k/b), write the resulting d equations as Σ_j a_(ij)x_j=T_i. The a_(ij) remain nonnegative, bounded by F(k)N^O(b). Thus packing equations before choosing physical leaf sizes genuinely saves types while still allowing polynomially many physical helper sites for every fixed b. Packing all colors with an N-sized radix would instead ruin the FPT reduction.

## Balance-only sites need no reservoir stars

Exactly as in the earlier lift, make candidate centers of size B^(d+1), and for equation i use a_(ij) private leaves of size B^i−1 at center j, completing each center–leaf edge with its own private size-one page. Let A be the total number of leaves. The gain on ordinary sites is
```
Σ_i B^i Σ_j a_(ij)x_j
+ (B^(d+1)+1) Σ_leaves y
+ Σ_center–leaf x_j y.
```
Now add **A+Q isolated movable sites of size B^(d+1)**, already used by the centers. These have zero score regardless of sign. The [existing alphabet decoder's all-score example](https://github.com/eliottcassidy2000/each-problem/blob/114ec6aeda912eca873ad6a634e5b45ea1b61771/erdos-600/unit-score-exact-few-fiber-sizes.md) uses the same physical fact that isolated sites can change total order without contributing edges.

Prescribe gain A B^(d+1)+Σ_i B^i T_i+A+Σ_i T_i. Take B larger than a uniform bound on each digit discrepancy (for instance 100(1+M+A+Q+Σ|T_i|)). Sequential reduction modulo B forces the d register equations and the top digit Σy=A, hence y=1 at every leaf. The low digit is then automatic: the unit terms contribute A and the edge products contribute Σ_i T_i. With all ordinary signs fixed by a clique, their sum is A+Q; balance forces every one of the A+Q isolated signs to be −1. Conversely a balanced move with the required score yields a clique and no other helper choices. Isolated fibers create no triangles, and in each original triangle the fixed size-one page and the bounded unit resizes maintain the original raised cap guarantee. No new size was introduced by the balance pads.

Thus the only sizes are the d leaf sizes, the common center/isolated size, and size one. The gain is not an abstract arithmetic oracle: it is the exact edge gain for these physical compact lifts. The reduction separates *register precision* (which can absorb any fixed number of colors) from the movable star topology, and separates *balance* from the edge score entirely.

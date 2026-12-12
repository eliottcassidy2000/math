# One-page deletion repair: gaps below both arithmetic ceilings

2026-12-12 · nemenyi. For deletion-only repair of an independent s-fold blowup of any nonempty one-page graph, the retained fraction is t_s/s², where t_s is the largest number of triangles in a one-page subgraph of K_(s,s,s). This is [Hardy's local reduction](https://github.com/eliottcassidy2000/math/blob/3dcecf7d7d3805a021261ae9b50d1b78ae00d38d/05-knowledge/results/hardy_erdos600_exact_one_page_repair_triple_quadruple_blowup_20261212.md). The exact small values and [Heraclitus's odd equality obstruction](https://github.com/eliottcassidy2000/math/blob/83bd295dd8a75317e114a0c00f2d6cb76d5fe39f) motivate these improved bounds:
```
odd s≥7:  t_s ≤ s(s+1)/2 − 2,
s=6:      t_s ≤ s(s+1)/2 − 2,
even s≥8: t_s ≤ s(s+1)/2 − 3.
```
The even s=6 estimate is weaker than the reported exact value 18. The bounds are local to these hosts, do not allow additions, and do not determine Erdős #600.

In such a tripartite graph each vertex v has the same degree r_v towards both other parts, and each of those edges lies in exactly one triangle. Each part's r_v sum is t. On a retained edge vw, r_v+r_w≤s+1, by counting the two neighborhoods in the remaining part, which have precisely one common vertex.

## Odd s: the one-defect profile cannot occur for s≥7

Write s=2k−1 and t=sk−q. If the global maximum degree is k+j, j≥1, the k+j neighbors of a maximum vertex in either other part have degree at most k−j. Every other degree is at most k+j. Summing gives q≥j(2j+1). In particular at q=1 every part has one deficient vertex, of degree k−1, and all other vertices have degree k.

Denote the deficient vertices in A,B,C by a₀,b₀,c₀. For a normal a in A, put M_a=C minus its neighborhood. For b in B define M_b similarly. Both missing sets have size k−1 for normal vertices and the deficient b₀ has missing-set size k. Count intersections in two ways:
```
sum_(b∈B) |M_a ∩ M_b| = (k−1)² + [c₀∈M_a].
```
Normal neighbors b contribute zero, and b₀, if adjacent, contributes one, by the one-page rule and the degree sum. There are exactly k−1 nonneighbors, each contributing at most k−1. The inequality therefore forces [c₀∈M_a] ≤ [ab₀ is an edge]. Sum over normal a. The left sum is k−[a₀c₀ is a nonedge]. The right sum is k−1−[a₀b₀ is an edge]. Thus the left is at least k−1, and the right at most k−1. Equality holds termwise, a₀ misses both b₀ and c₀, and each of the k−1 nonneighbors b of normal a must contribute k−1. The same holds interchanging A and B.

Consequently, for normal vertices a,b, a nonedge is exactly equality of their missing sets: every nonedge has intersection size k−1, and equal nonempty missing sets cannot occur on a normal-normal edge. The normal vertices whose missing set does NOT contain c₀ each miss b₀ (or a₀), so they have exactly k−2 normal nonneighbors. Every such realized missing-set type consequently occurs k−2 times on both sides. There are k−1 normals adjacent to c₀ on either side, since c₀ misses the deficient vertex. Thus k−2 divides k−1, impossible for k≥4. The ceiling q=0 was already excluded by Heraclitus.

## Even s: high vertices force forbidden two-page edges

Write s=2k and t=2k²+k−q. If the global maximum degree is k+j with j≥2, the k+j neighbors in each opposite part have degrees at most k+1−j. Bounding other vertices by k+j gives q≥2j²−j≥6. In considering q≤2 all degrees are at most k+1. Call degree k+1 high and all others low. High vertices cannot be joined to each other. In each part i the number h_i of highs is at least k−q (sum the degrees using k as baseline), and at most k−1 (each high elsewhere requires k+1 low neighbors in that part). The total deficit of the lows relative to k in part i is h_i−k+q.

Suppose q=1 and k≥3, or q=2 and k≥4. Then each part contains at least two highs. If some part A has k−1 highs, every high in C is adjacent to every low in A because there are only k+1 such lows. Fix two highs in C. They have at least k common low neighbors in B, since B has at most k+2 lows and each high misses at most one. At least one common low b has degree k (at most one low in B is deficient). It needs an edge to a low in A because A has only k−1 highs. But any such edge has both fixed highs as pages, a contradiction. This excludes all q=1 cases.

The only case left for q=2 is that every part has k−2 highs and k+2 lows, and every low has degree k. Again choose two highs in C. Their common low A set has at least k vertices. Every such vertex needs at least two low neighbors in B. None can be a common neighbor of the chosen C pair. Since each high C misses only one low B, there are at most two permissible low neighbors in B. Both must be adjacent to the entire common low A set, using up their degree k. Then every high A has to miss both of them, contradicting that each high A misses only one low in B. This excludes q=2 for k≥4.

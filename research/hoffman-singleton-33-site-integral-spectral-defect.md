# Every 33-site Hoffman–Singleton remainder has a hexagon

This raises [the hidden-color read bracket](https://github.com/eliottcassidy2000/math/blob/ef3d02080bf39fa5864deef4bbc1e7ae586b6089/research/hoffman-singleton-adaptive-ferrers-17-to-24-bound.md) to **18–24**. Like [the parallel integral rounding for conditional degree 57](https://github.com/eliottcassidy2000/math/blob/31bd3385a05057da984b178da1e2d7c545c69ade/research/ramanujan_moore_57_integer_spectrum_observation_bounds.md), the method first keeps integers in the spectral projection. Here it then follows the locations of the exceptional integer entries. The [marked Petersen atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/petersen-pentagon-pollock-smooth-lifts-and-rule90.md) is the starting distinction between a physical read and a deleted neighborhood. This does not alter the imposed six-pin result.

## Spectral compression to two marked defects

Let A be the 50-vertex adjacency matrix, B=A+3I, x the indicator of a 33-site remainder S, and e its induced edge count. Then B²=5B+J and B1=10·1. Put δ=Bx−6·1. Directly,
`Aδ=2δ+3·1,  Σδ=30,  Σδ(δ−1)=10e−606.`
Thus e≥61 since all terms δ(δ−1) are nonnegative. If e≥62, the average degree a≥124/33 violates the three-path bound a[(a−1)²+1]+1≤33 from the earlier note. Only e=61 remains. Exactly two entries of δ are exceptional, each −1 or 2, because their total excess Σδ(δ−1) is four. The other entries are 0 or 1. Outside S an entry 2 is impossible, and any outside entry 1 has all seven neighbors inside S.

## When an exceptional entry lies inside

Write r for the number of exceptions inside S, k=2−r, and W for the sum of δ_iδ_j over *internal* edges. Then Σ_S δ=23 because δ_i=d_S(i)−3, and Σ_S δ²=23+2r. Similarly the two sums outside are 7 and 7+2k. The total edge-product touching both sides is at most 35+4k: multiply the equation Aδ=2δ+3 by δ at each outside vertex and sum; the outside-only edge-product is nonnegative because an outside 1 has no outside neighbor and other nonzero outside entries are −1. Doing the same internal sum yields
`2W ≥ (115+4r)−(35+4k),  so W≥36+4r.`
The number of unoriented nonbacktracking three-edge paths, obtained by the middle edge, is exactly
`Σ_{ij∈E(S)} (2+δ_i)(2+δ_j) = 428+4r+W ≥ 464+8r.`
If r≥1 this exceeds binom(33,2)−61=467. This is impossible without a hexagon.

## When both exceptions lie outside

Both exceptions are now −1. Inside there are 23 degree-four and ten degree-three vertices; W counts the degree-four to degree-four edges. The previous inequality is exact after restoring the outside-only edge-product, so W=36 or 37 depending on adjacency of the two exceptions. There are 92−2W = 20 or 18 mixed-degree edges.

Count only **directed** nonbacktracking three-edge paths starting at degree-four vertices. For a middle vertex of the first two edges, say v, put t=# of its degree-four neighbors and d=d_S(v). Its count is t(2d+t−3): choose one of the t starters, then a different neighbor w, then one of d_S(w)−1 last edges. The degree-four middle vertices have total t≥72. Discrete convexity gives a contribution of at least 20·3(5+3)+3·4(5+4)=588. The degree-three middles have total t≥18 and contribute at least 2·1(3+1)+8·2(3+2)=88. The sum at least 676 exceeds the available 23(32−4)=644 ordered pairs starting at a degree-four vertex and ending at a nonneighbor distinct from the source. Short-path uniqueness fails, and girth five makes the resulting hexagon induced.

Thus a transcript of 17 unchanged reads still leaves a forbidden cycle. The construction of a 24-read upper bound remains valid. The obstruction is in the 50-slot Ferrers guard, not a statement about what curves occur on the determinant cover.

**Follow-up.** The abstract observer optimum is **24**, by [Ramanujan’s exact census](https://github.com/eliottcassidy2000/math/blob/62251a5dee350f563cc9ea2818bce1aaa83332f1/research/ramanujan_hoffman_singleton_exact_twenty_four_observed_reads.md) and [the independent exact census](https://github.com/eliottcassidy2000/math/blob/70f635af1a69c298b63dafaa00754fa5495deca8/research/hoffman-singleton-ferrers-observer-exact-twenty-four.md). The latter replay agrees on all five remaining shore splits. The argument above remains a search-free lower bound; it is not the exact census.

# Erdős #1033 and #600 meet at a strict tradeoff between triangle degree sum and book size

Dec. 12, 2026. **PROVED joint obstruction above Mantel and an all-edges-covered construction.** [#1033](https://www.erdosproblems.com/1033) minimizes the largest degree sum of a triangle above the Mantel threshold; [#600](https://www.erdosproblems.com/600) asks for density forcing a book of prescribed size under the extra condition that every edge lies in a triangle. Its near-threshold variants include graphs *below* Mantel. Write S=max_(uvw triangle)(d(u)+d(v)+d(w)), and b=max_(uv edge)|N(u)∩N(v)|.

## Local dictionary

For one triangle T, let q_i count outside vertices with exactly i neighbors in T and write b_e for the three edge codegrees (including the third triangle vertex). Direct counting gives
```
 Σ_(v∈T) d(v) = n + Σ_(e∈T) b_e − q_0 − q_3.
```
Thus a high degree sum forces at least one thick edge in the same triangle: b ≥ (S−n)/3, with the two displayed loss terms giving the exact difference. The converse does not follow: a book may be located away from a degree-sum extremizer, or its pages may give large overlap rather than large coverage. Above Mantel the separate book theorem is stronger than the numerical bound from this identity alone.

## A quantitative incompatibility near the two extrema

For every graph with m>n²/4 and S/n=3/2−3x<3/2, we have
```
 b/n > 1/6 + 8x³ = 1/6 + (8/27)(3/2−S/n)³.
```
This applies in particular to the triangle-covered graphs of #600 that are above Mantel. It is complementary to, not a solution of, the below-Mantel regime.

Proof. Let L consist of vertices of degree at most (1/2−x)n. Every triangle meets L by the definition of S. Put r=|L|. The induced complement of L is triangle-free, so
```
 m ≤ (n−r)²/4 + r(1/2−x)n = n²/4 + r²/4 − xnr.
```
Strict Mantel surplus implies r>4xn; in particular x<1/4. Thus V=Σ_v(d(v)−n/2)²>4x³n³.

Use the [Bollobás–Nikiforov book inequality](https://arxiv.org/pdf/math/0405080), equation (8), with t the number of triangles:
```
 (6b−n)t ≥ b(Σ_v d(v)²−nm) = b(V + n(m−n²/4)).
```
The right side is positive, so ε=b/n−1/6>0. Using t≤bm/3 and cancelling b yields V≤n((2ε−1)m+n²/4). If ε<1/2, since m>n²/4 we obtain V<εn³/2. Combined with the deletion bound this gives ε>8x³. If ε≥1/2 the conclusion already follows from x<1/4.

For instance, S≤1.464n implies b/n>1/6+0.000013824. The [published butterfly upper construction](https://woutercvb.github.io/Erdos1033_smalloptimization.pdf) does have triangle degree sum below 1.464n asymptotically; all its edges lie in triangles once each partial bipartite pair has nonzero degree at every vertex. There is no need to assume the unreviewed sharp #1033 lower bound to see the incompatibility. In fact the butterfly's book size is asymptotic to 0.427278n: each edge between its two equal outer wings sees the whole center part, and its other edge types see no larger page set.

## The small-book end is realizable even with every edge in a triangle

Begin with a triangular prism blow-up: three top parts of size k+d, three bottom parts of size k−d, complete across each of the three within-layer part pairs and across the three corresponding vertical pairs. Within parts there are no edges. In the bare prism the vertical edges have **zero** pages, so it fails the premise of #600. Repair it by adding three distinct vertices h_i, the ith adjacent exactly to the ith top and bottom parts. Each vertical edge now gets one page, each new edge gets the opposite part as pages, and within-layer edges were already covered.

Take k≥4 and d=ceil(√(k+1)). Then the exact parameters are
```
 n=6k+3;
 m=9k²+3d²+6k > n²/4;
 b=k+d;
 S=9k+3d+3.
```
For the last formula, top and bottom vertices have degree 3k±d+1 and the three new vertices have degree 2k. Triangles are either one of the two layer types or a vertical edge plus its h_i, the last having sum 8k+2. The edge surplus is 3d²−3k−9/4≥3/4. In particular b/n→1/6 while S/n→3/2, so the 3/2 endpoint under asymptotically smallest book size survives the extra hypothesis in #600. This does not sharpen the classical unrestricted exact rounding of the n/6 book theorem.

The bridge is the *tradeoff*, not shared numbers: large triangle sums give page count locally, but trying to make both maxima small competes with the degree variance imposed by a small book. No full determination of e(n,r) or proof promotion for #1033 is claimed.

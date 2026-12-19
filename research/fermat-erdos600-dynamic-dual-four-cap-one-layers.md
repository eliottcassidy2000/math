# Four cap-one layers from the triangle dual of a cap-two graph

**Status: exact finite transfer for [Erdős #600](https://erdosproblems.ai/problems/600), not its asymptotic solution.** This gives an extraction/certificate direction complementary to the existing clone-and-delete (cap-one to cap-two) direction. It also distinguishes the triangle-degree observer used in [#1033](https://erdosproblems.ai/problems/1033) from the page multiplicity observer.

Write F_b(n) for the maximum edge count when every edge is in at least one and at most b triangles. Let G be any cap-two graph on n vertices; let E_1,E_2 be the number of edges in exactly one and exactly two triangles. There exist four spanning cap-one subgraphs G_1,…,G_4 such that **every edge of G appears in exactly as many layers as its triangle multiplicity**. The original triangles themselves partition into the four layers.

## Why a proper coloring alone fails

Make a simple dual graph D, with one vertex per triangle of G and an edge when two triangles share a base edge. Two distinct triangles share at most one edge, and no edge of G is on more than two pages, so D has maximum degree three. For a color class C of triangles, let G_C be their edge union. Even if C is independent, an unselected triangle can reappear in G_C: each of its three edges might be supplied by a different selected neighboring triangle. This happens exactly when a degree-three dual vertex has all three neighbors in C. A named base edge and its original supporting page must therefore be kept distinct.

Accordingly the exact condition for a partition of the triangles to give cap-one edge-union layers is a proper coloring of D in which no degree-three vertex has monochromatic neighborhood. Necessity of properness follows from the common edge. Necessity of the degree-three condition follows from the reappearance, which immediately puts one shared edge in its selected page as well as its unselected page. Conversely if both conditions hold, every triangle in G_C is selected and each edge is in precisely one selected triangle.

A dynamic coloring is a proper coloring where each vertex of degree at least two has at least two neighbor colors. Use the subcubic four-color theorem of [Lai, Montgomery and Poon, Upper Bounds of Dynamic Chromatic Number](https://combinatorialpress.com/article/ars/Volume%20068/volume-68-paper-20.pdf), component by component. The sole C₅ exception causes no difficulty: that component has no vertex of degree three, so any proper three-coloring meets the weaker condition. This proves the four layers. Each edge is counted in the colors of its pages, and their colors are distinct.

## Consequences and controls

```
sum_i e(G_i) = E_1 + 2 E_2 ≤ 4 F_1(n).
sum_i d_(G_i)(v) = d_G(v) + d_{two-page}(v).
```

In fact the first conservation identity works for arbitrary nonnegative weights on edges. For any fixed vertex triple, its summed ambient degree across the four layers is exactly the old degree sum plus the double-page degree sum. This is a concrete shared ledger with #1033, not an implication from its above-Mantel threshold.

If every base edge is double-covered, one cap-one layer retains at least half the edges. In general one retains at least (E_1+2E_2)/4. Thus an extremal G at cap two satisfies F_2(n)+E_2(G)≤4F_1(n). The number four in this **triangle-union** decomposition cannot be lowered in general: G=K₄ has four triangles and its dual is K₄. The pure-double-covered factor 1/2 is attained there and on disjoint unions of K₄ when extraction is within the given host. This is not a claim that the extremal #600 ratio approaches two.

Failure witness for the unmarked shortcut: make a base triangle and, on each of its three edges, a second triangle using its own private new tip. The three new triangles are independent in the dual K₁,₃, but selecting all three recreates the old triangle; the naive union is not cap-one. Using the two colors on the leaf neighborhood (or the full dynamic coloring) excludes that error. The useful next test is whether near-extremal cap-two hosts admit fewer layers or stronger weighted extraction, rather than expecting the unrestricted asymptotic ratio from the four-color bound alone.

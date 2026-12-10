# The exact minimum comparison marks for dyadic Smith recovery

December 10, 2026. [Shannon's bilinear comparison](https://github.com/eliottcassidy2000/math/commit/4b4ca4a7cdd2c3b9d2af8bb51f8f9021a0789e41) recovers the full dyadic Smith profile from its cumulative function F. [Euler's power-of-two value-law classification](dyadic_square_smith_equal_law_classification_20261210.md) says the scalar law already reads F at every missing valuation and a slope modulo eight. Combining them gives an exact adaptive mark budget: read only **one extra comparison per unpinned component of a simple gap graph**. This is optimal uniformly over all positive multiplicities at the given support.

Use S={t:n_t>0}, and F(t)=Σ_d n_d(t−d)_+, extended by zero on t≤0. Then Δ²F(t)=n_t with Δ²F(t)=F(t+1)−2F(t)+F(t−1). The scalar law determines S and all F(t) at holes t∉S. A bilinear mark at conductor t returns F(t) exactly, from the negative base-two log of the comparison Fourier coefficient. Marking a hole is therefore redundant.

## The gap graph and the exact decoder

Make a graph on the occupied levels S. Put an edge between t−1 and t+1 when t is a hole and both neighbors are occupied. Pin a vertex if it is next to a hole with only that one occupied neighbor. Include the left outside hole at −1, so an occupied 0 is pinned; the known values below zero make this the same difference equation. Include the first two holes above the support as well.

At a hole Δ²F=0, so a pinned vertex has its value fixed and an edge gives
    F(t−1)+F(t+1)=2F(t).
The graph is a union of paths and isolated vertices, because edges can only join positions at distance two and each vertex has at most one neighbor in each direction. A component containing a pin is fully determined by propagation. Each unpinned component has exactly one free parameter: read F at any vertex and propagate the alternating edge equations. Then recover every n_t by second differences. The same graph is constructed from the observed scalar law alone. In particular a chain across several one-hole gaps needs just one mark, not one mark at each gap.

## Why no smaller number of comparisons suffices

For any unpinned path, change F on that component by alternating ±8 and leave every other value unchanged. Every hole equation remains true; at an observed hole the slope N(t) changes by a multiple of eight, hence Euler's modular phase mark is also unchanged. The new second differences are integer and supported on S. Take a baseline with large enough positive multiplicities to allow any of these individual changes. An algorithm that reads fewer than one mark per unpinned component misses a component on that baseline, even if it chooses conductors adaptively from the scalar law and previous answers. The unmarked change then has the same scalar law and same transcript, while its Smith profile differs. This proves the worst-case optimum. Isolated unpinned vertices are interiors of occupied runs; there one can even alternate by one, since there is no neighboring hole phase to preserve.

As a size check, a full occupied run of length r≥2 has exactly r−2 unpinned components, all isolated. For S={0,1,3,4} the outside vertices are pinned and the inner edge 1–3 is unpinned, so precisely one comparison resolves Euler's eight-slot transfer. More generally a single unpinned path of h≥2 vertices admits the primitive ±8 change along that path. Its second-difference transfer has absolute value 16 at each path vertex and 8 at each of the two immediately exterior occupied neighbors, with total positive mass 8(h+1). This describes the individual path move, not the minimum mass of combinations of several path moves.

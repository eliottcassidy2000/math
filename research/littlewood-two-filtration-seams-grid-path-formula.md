# The independent-grid two-seam maximum is a sum over paths

A closed form for a commensurate case of the [fixed-grid seam LP](https://github.com/eliottcassidy2000/abstract-structures/blob/50469c436877b0d4e2a11b356ebf19b15f4625dd/research/shannon-sum-filtration-seams-with-fixed-grid.md). Let U,V have uniform marginals on [0,1] and independent bins in the equal k-by-k grid, so every cell has mass 1/k². Fix two distinct thresholds s<t with k(t−s) an integer at least 2. Let f be the common fractional part of ks and kt.

Cut each bin at fractional position f, dropping intervals of length zero. In each of the two resulting length types h/k, h=f or 1−f, form a bipartite graph of row pieces and column pieces. Put an edge when one of the two reflections y=s−x or y=t−x maps the row piece onto the column piece. Each reflection preserves length type. Their union is a collection of paths: going through two successive edges of different colors translates by ±(t−s), and following alternating colors keeps the nonzero translation in the same direction, so there is no cycle. The separation condition ensures no original grid cell carries positive lengths of both seams.

Write B=kh. In a path of m edges the maximum total seam mass, in units of 1/k², is exactly

    ceil(m/2) B,                  0≤B≤1;
    floor(m/2) B + (m mod 2),    1≤B≤2;
    m,                           B≥2.

Thus sum these values over the paths and divide by k². For B≤1, pair adjacent edges to get an upper bound, with a leftover edge of mass at most B. Alternating B and zero attains it. For 1≤B≤2, the same pair bound holds with leftover at most one; alternating one and B−1 attains it. For B≥2 fill every edge. These proofs use the per-piece marginal capacity B and the per-cell capacity one. Realize each chosen edge mass uniformly along its reflected piece. In each row and column bin split the residual marginal measure among its cells in proportion to their remaining quotas, then join each pair of equal-mass residual measures by their normalized product. The residuals are absolutely continuous and add no seam mass.

When both thresholds lie on grid lines, the answer simplifies further: each seam fills every eligible cell to its quota simultaneously (k≥2). For s=3/4 and t=5/4 at k=4 this gives 6/16 in total. More generally the shared-cell case k(t−s)=1 is not claimed: its adjacent diagonals can use the same original cell and couple the two length types. The formula is for scalar uniform joint ranks, not a simultaneous split of three vector-space flags or a descent assertion.

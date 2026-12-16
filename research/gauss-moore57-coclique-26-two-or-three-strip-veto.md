# Two or three named strips already refute the 26-cell negative core

This is a locality improvement to [Cauchy's exclusion of the 26-cell core](https://github.com/eliottcassidy2000/math/blob/956fda84abac82785d5576ee9930454d73bfe0b7/research/moore57-397-coclique-excludes-26-nine-contact-cells.md), using [Hadamard's forced border](https://github.com/eliottcassidy2000/math/blob/c0e5fda01e6d1bca8ccb46e54c238b8b43abb015/research/moore57-397-coclique-26-core-forced-border-and-deficiency.md). No row-zero matching is needed: the inconsistency is already in just two or three strips of the four remaining rows. This is not an exclusion of cores with 27–31 sites.

Number the zero rows and columns from 0 to 4 so the hole is (0,0); name the extras x=(0,5), y=(5,0). The eight inner neighbors of x,y form two disjoint transversals X,Y of the inner 4-by-4. Normalize X to the diagonal. The permutation p recording Y is a derangement, and simultaneous permutations of indices 1 through 4 leave exactly the representatives (12)(34) and (1234). The fixed graph comprises xy and the eight edges from x to X and y to Y.

Each inner row has one Y-site using its neighbor slot in row 5 and four other sites with no neighbor in row 5. All internal degrees equal four. Therefore each non-Y site must meet each other row 0–4 exactly once. Row zero has no missing slot: its four internals have no row-five adjacency, and x has one neighbor in each of rows 1–4. Each Y-site therefore misses precisely one of the other rows 1–4. By symmetry of the matching, those four omissions pair into a perfect matching M on {1,2,3,4}; the affected strips omit the two Y-sites and match their other four sites, while the other strips are full permutations. There are three possible M.

Enumerate the matchings in just the specified strips of this table:
```
p          M       strips        candidate counts   DFS nodes   packet tests
(12)(34)   12|34   13,14         3,3                4           15
(12)(34)   13|24   12,13,14      10,7,3             4           57
(12)(34)   14|23   12,13,14      10,3,7             4           57
(1234)     12|34   12,13,23      8,3,5              5           63
(1234)     13|24   12,13,14      5,7,5              7           69
(1234)     14|23   12,13,14      5,3,8              4           39
```
For each strip, enumerate bijections of its two allowed slot lists. Reject a trial edge if the endpoints already share a row or column, a vertex would get two neighbors in a row or column, the edge goes from X to Y (it would close a square through xy), or its addition closes a triangle or square. To test a packet jointly, start with the fixed edges and insert the candidate edges of the chosen strips one by one. Testing whether endpoints already have a common neighbor or a length-three path is exact for short cycles. Every true core survives each such check, so once all small strip packets are refuted no choice of the other strips can repair them. The executable replay needs no graph or optimization package.

This makes one width distinction concrete: the proof uses a few *named overlapping* matchings, not their independent admissible counts. Compare the [marked plaquette XOR obstruction](https://github.com/eliottcassidy2000/math/blob/c2f27863c61ef6e8b311a5fa3cd750f275bae0f1/research/moore57-plaquette-self-pairings-joint-xor-obstruction.md), with the next target to find similarly small forced overlaps inside the larger 27–31 cores. Archive samples: [prime-power cyclotomic compression](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/absolute_cyclotomic_nonsquarefree_primitive_comparison_rank_20261210.md), [aliquot–Mathieu marked sign carrier](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/aliquot_mathieu_mod19_phase_and_integral_lift_20261209.md), [height-bounded common lift](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/absolute_shtuka_ray_mark_height_20261209/README.md).

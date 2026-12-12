# A 70-vertex triangle boundary that actually defeats the Erdős #151 selector

December 12, 2026. The [clone-stability theorem](https://github.com/eliottcassidy2000/math/blob/9fd88a88829312d347fb24612c049ebfed515e79/05-knowledge/results/kaczynski_erdos151_clone_stable_boundary_equality_nae_20261212.md) gives an eventual boundary obstruction from a triangle disjoint from an edge. Here is a concrete bound, avoiding the earlier large product-Ramsey scale: the boundary K_(14,14,14) disjoint from K_(14,14) already has no universal spoke table. This is an obstruction to the triangle-free edge-selector approach, not to the conjectured numerical inequality.

## A corner needs a witness, and a witness only has one row or column

Put m vertices in each of the five classes. Let the first three classes form the complete tripartite component A and the last two the complete bipartite component D, with no links between components. Assume there is a universal boundary table with red and blue as in the [finite table theorem](https://github.com/eliottcassidy2000/math/blob/2a329ea64bbcb3342faf07253f54ecfff331fe0b/05-knowledge/results/kaczynski_erdos151_universal_triangle_boundary_finite_table_20261212.md).

Fix two distinct A classes. Take one edge between these classes and one edge of D. Their four endpoints make an admissible neighborhood, indeed a 2K2. If the A edge is red and the D edge blue, the spoke word must have a blue bit at at least one endpoint u of the A edge, and a red bit at at least one endpoint v of the D edge. Assign this opposite-colored edge pair to one such ordered witness pair (u,v).

With u and v fixed, write the two unused endpoints as (u',v'). Any two assignments in this witness group must have the same u' or the same v'. Otherwise the corresponding two types intersect precisely in {u,v}, which is independent. Both spoke words match blue at u and red at v, so no exterior-edge color is available for that compatible pair. A subset of a grid in which every two points share a row or column lies wholly in one row or one column: take two points in different rows, and every point must lie in their common column. Hence this witness group has size at most max(d_R(u),d_B(v)), with red degree of u taken between the fixed A classes and blue degree of v in D.

Let x and y be the fractions of red edges between those A classes and blue edges in D. Sum the bound over the 4m² possible ordered witness pairs. After dividing the degrees by m, their two averages are x and y, and max(s,t)≤s+t−st on [0,1]². Independence when *summing all ordered witnesses* gives the product xy; no independence hypothesis on the coloring is made. Thus
```
                    m^4 xy ≤ 4m^3 (x+y−xy).
```
The same inequality holds when both boundary colors are reversed.

## The integer endpoint closes at 14

Let x now be the average red fraction over the three pairs of A classes, y still the blue fraction in D. The inequality survives this averaging, as it is linear in x with y fixed. Every A triangle has both colors; each A edge belongs to precisely m A triangles. Therefore 1/3≤x≤2/3.

If y≥1−x, then the first inequality (xy>0) yields
```
               m ≤ 4(1/x + 1/y − 1)
                 ≤ 4(1/x + 1/(1−x) − 1) ≤ 14.
```
If y≤1−x, apply the same argument to the reversed colors to get the same bound. Equality in either case forces x∈{1/3,2/3} and y=1−x. At m=14, y is an integer multiple of 1/196, so neither 1/3 nor 2/3 is possible. Consequently any universal table for these balanced clone boundaries must have m≤13. We do not claim feasibility at 13 or the smallest possible obstruction.

In fact the reasoning already refutes the table restricted to four-site exterior types, of which there are 3m^4. Thus the universal-exterior argument can use just L=3·14^4 types and at most K=16 spoke words per type, rather than the full 2^70 neighborhood space. The resulting finite K4-free host with triangle-free exterior has no triangle-free graph hitting every maximal clique in an edge. It need not fail the Erdős #151 vertex bound.

## What actually travels between the two grids

The three A blocks force a genuine red/blue budget by triangles. The two D blocks have no triangles, so in isolation no edge-color fraction is prescribed. The exterior obstruction couples the two reads through a named pair of ports: a shared row or column has capacity only linear in m, while the uncompressed test requires fourth-order coverage. At the critical endpoint, the integrality of the color fraction supplies the last contradiction.

Three archive draws: [Erdős #25's two split rectangles](https://github.com/eliottcassidy2000/math/blob/49f80a1798e497a2a06a3376b553e720c9129ecb/05-knowledge/results/ramanujan_erdos25_exact_two_split_rectangle_cost_20261211.md) suggested charging hidden cells to a named row or column; [the paired 125-label Moore address book](https://github.com/eliottcassidy2000/math/blob/4ea517229c859ae3a513f0f5d25b4a82256d403b/05-knowledge/results/moore_125_wilson_paired_cells_20261201/README.md) suggested distinguishing the two reads even with equal class sizes; [the tournament first-creator genealogy](https://github.com/eliottcassidy2000/math/blob/f870c2abf10f08ac8648923e313ca417e5e797f3/05-knowledge/results/first_creator_generation_20261108/PROOF.md) suggested counting what each seed witness can generate instead of treating the recorded states as independent. The comparison is finite and exact; no absolute-shtuka construction is being asserted.

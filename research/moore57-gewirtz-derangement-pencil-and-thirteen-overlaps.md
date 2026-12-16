# Gewirtz derangement traces narrow the marked Moore edge to thirteen overlaps

The [rooted holonomy reduction](https://github.com/eliottcassidy2000/math/tree/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/05-knowledge/results/moore57_primitive_holonomy_20261207) leaves Gewirtz-type actions alongside alternating and symmetric holonomy. The [two-ended congruence](https://github.com/eliottcassidy2000/math/blob/28a525faa6b9e0c308430ba0273c44d11f2353b7/research/moore57-double-gewirtz-edge-overlap-congruence.md) left 58 arithmetic overlap values for a marked edge when both ends have a Gewirtz mark. Use the action on the *named* 56 slots to reduce this to 13, and obtain a local conservation rule at a single Gewirtz end. These remain conditional tests, not a proof against the unrestricted Moore graph.

## Census of a derangement's marked displacement

Let C be Gewirtz adjacency on the 56 slots and g a derangement in its full automorphism group, the GAP primitive group (56,5). Count u(g)=#{x: C[x,gx]=1}. The exact census is:
```
u(g)          8      14     20
derangements 24360  11520   5040
```
Moreover u=14 holds exactly at orders 7 and 14. Each possible case u=20 has order 2, 6, or 8 (some derangements at orders 6 and 8 instead have u=8). The type with every slot cycle divisible by four is the cycle partition 4²8⁶, and it has u=8. Thus four-divisibility of a return by itself is compatible with the larger Gewirtz group; a Moore completion needs additional compatibility between the several returns. The balanced-half 29-seam case has since been excluded by [the separate leakage argument](https://github.com/eliottcassidy2000/math/blob/2d5e9bdebe5c99ccbc793dd37ca6872ba433848a/research/moore57-balanced-half-fibers-at-least-thirty-mixed.md).

## Exactly twenty units per normalized branch pencil

For any two branches at a Gewirtz root, the normalized two-step transports, together with the normalized direct edge, are a sharply transitive bank. The direct edge gives identity and the other 55 permutations are derangements. Since the sum of their permutation matrices is J, reading the marked adjacency gives sum u(g)=560 (identity contributes zero). Thus if n14 and n20 are the multiplicities with those displacements,
```
n14 + 2 n20 = 20.
```
In particular at most 20 triangle returns per branch pair have order divisible by seven, at most 10 are involutions, and at least 35 returns have displacement eight. This is a constraint on an actual common marked chart, not one on the cycle inventory after labels are forgotten.

An edge-rooted grid with a Gewirtz mark at its column end gives the same pencil per row, because each cell has one grid neighbor in each other column. If the row end is also Gewirtz, there are 560 ordered adjacent row pairs. Their row-matchings are derangements preserving the column graph: they cannot fix any column because grid edges stay off their row and column. Consequently the oriented overlap T of the two marks lies in [560·8,560·20]. Intersect with the existing congruence T=400 mod 540. The remaining **undirected overlaps are 2360+270j, 0≤j≤12**. No one of these thirteen is claimed realizable.

## Replay using primary GAP data

Read the two generating permutations in the (56,5) entry for degree 56 from the [pinned PrimGrp data](https://github.com/gap-packages/primgrp/blob/6e7eef8e1cc237d47ac43e568af6188455d42ffa/data/gps1.g). Breadth-first closure on permutations gives 80,640 elements. Generate the orbital on ordered distinct pairs of size 560 by the same two generators, giving the degree-ten adjacency C. For every permutation reject those with a fixed point, count the edges (x,gx) in the 560-pair set and its slot cycles. This is a complete finite census of the maximal Gewirtz action, not sampling or enumeration of Moore completions. A smaller Gewirtz action inherits every exclusion obtained from the full action.

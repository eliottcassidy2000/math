# Erdős #151: a finite exact test for a universally extendible triangle boundary

December 12, 2026. [Littlewood's selector](https://github.com/eliottcassidy2000/math/blob/94acb671e6aa9e26a6ae427026f995c9c304a9a1/05-knowledge/results/littlewood_erdos151_eight_vertex_triangle_boundary_selector_20261212.md) and [Gauss's join repair](https://github.com/eliottcassidy2000/math/blob/24382ebff2df06f783c2b92b1a2edfc461f02e00/05-knowledge/results/gauss_erdos151_join_boundary_nine_vertex_completion_20261212.md) give sufficient tests for triangle boundaries in K4-free graphs. The result below gives an exact finite decision test for a stronger property than the numerical Erdős #151 bound: whether **every** K4-free completion with triangle-free exterior has a triangle-free edge selector meeting all nontrivial maximal cliques.

## Boundary-table theorem

Fix a finite K4-free graph B, with marked vertices S. A type U is any subset of S inducing no triangle. Declare two types U,V (allowed to coincide) compatible when S[U∩V] is independent. These are all locally possible neighborhoods and adjacencies for a triangle-free exterior: any exterior vertex connected to a boundary triangle produces a K4, and two adjacent exterior vertices connected to both endpoints of a boundary edge produce a K4.

A table consists of a red/blue coloring of B and, for each type U, one named red/blue spoke word c_U on U. Require:

1. No boundary triangle is monochromatic.
2. For every type U and each boundary edge ij contained in U, the triangle formed by ij and c_U(i),c_U(j) is not monochromatic.
3. For every compatible pair U,V, there are not simultaneously a common boundary vertex i with c_U(i)=c_V(i)=red and a common boundary vertex j with c_U(j)=c_V(j)=blue.

Then such a table exists **if and only if every K4-free G with induced boundary B and triangle-free G−S admits a red/blue edge coloring without a monochromatic triangle**. Equivalently every such G has a spanning triangle-free edge selector meeting all nontrivial maximal cliques in an edge. In the positive case #151 follows. A negative answer concerns the selector property, not necessarily the inequality.

The equivalence of the two certificate formulations in a K4-free graph is direct. Every triangle is a maximal clique, so an edge selector gives at least one red edge and cannot give three. Conversely, for the red graph of a valid coloring add all ambient edges on no triangle. Those are exactly the maximal two-cliques and their addition makes no triangle.

## Sufficiency and exact matrix read

At an exterior vertex with neighborhood U use c_U. For an exterior edge xy, the type pair is compatible. A shared red spoke forces xy blue, and a shared blue spoke forces it red. Clause 3 ensures these demands never conflict, so any remaining choice works. The exterior has no internal triangle; clauses 1 and 2 handle the other cases.

The table is a finite SAT instance (at most |E(B)|+|S|2^|S| bits). Clause 3 is a four-literal forbidden configuration for each ordered pair of common vertices. For a compatible self-pair U,U the type is independent, and clause 3 forces c_U to be constant. Thus there is an exact compression before searching, not merely a candidate color scheme. With row matrices R and A for the red and blue spoke supports, the allowed type-pair support is the complement of supp(R R^t) ∩ supp(A A^t) on the declared compatibility mask. One needs the Hadamard intersection of the two marked products, not row totals.

## Necessity: one universal, triangle-free exterior tests all tables at once

Let L be the number of admissible types and K=2^|S|, an upper bound on spoke words of any type. Build a block V_U of N vertices of each type, and connect each completely to the fixed neighborhood U in the boundary. On the exterior, we claim that one can simultaneously arrange:

* the exterior is triangle-free and uses edges only between compatible types;
* for distinct compatible types, every pair of subsets of their blocks of size at least N/K has an edge between them;
* for a compatible self-pair, every subset of its block of size at least N/K has an internal edge.

Here one may take N=O(L^3 K^6) with an absolute constant. Proof: choose N a sufficiently large absolute constant times L^3 K^6 (round to integer), and independently include each allowed exterior edge with probability p=1/(100 L^(3/2) K sqrt(N)). For a required test of subsets the expected edge count is at least M=pN^2/(4K^2); for a self-pair use binomial(|subset|,2)≥N^2/(4K^2), taking N/K≥2. A binomial lower-tail bound bounds the chance of fewer than M/2 edges by exp(−M/8). There are at most (L+1)^2 4^N tests, and the chosen order of N makes the union of failures have probability below 1/4: M/N= sqrt(N)/(400 L^(3/2) K^3) is an arbitrarily large absolute constant. The expected number of exterior triangles is at most (LN)^3 p^3/6, whose ratio to M is at most (2/3)L^3NK^2p^2=1/15000. By Markov's inequality there are fewer than M/4 triangles with probability above 3/4. Therefore some realization meets both conditions. Delete one edge from each surviving triangle, using at most the original triangle count. All required subset tests still have an edge.

This completed host is K4-free: a K4 with one exterior vertex is excluded by the types, with two by compatibility, and with three or four by the triangle-free exterior. Suppose it has a valid coloring. For each U pick a most frequent spoke word in V_U, seen on at least N/K vertices. These words and the boundary colors satisfy clauses 1 and 2. The robust subset property gives an exterior edge joining the chosen frequency classes for every compatible pair, including a distinct-vertex edge for a compatible self-pair. Its color excludes a pair of opposing forced demands, exactly clause 3. This supplies a table. Conversely, if the finite table is unsatisfiable, this universal host cannot have the edge-selector certificate.

Thus a choice of boundary B needs to be tested against **one** finite host (or equivalently a SAT instance), not an unbounded succession of possible exteriors. The statement applies to any fixed finite palette of q colors if the requirement is to avoid monochromatic triangles: use K=q^|S| and demand that the common matched-spoke colors on a compatible pair do not exhaust the palette. Only the two-color version yields this particular edge selector.

## Research impact and archive inputs

The size parameter is the boundary, not the order or degree of G. This test covers the exact remaining certification question beyond the nine-vertex boundary result; no census at size ten is asserted. The more ambitious step is to turn a failed SAT boundary into a different numerical certificate for b(G)≥H(n), or to prove the table always passes in a larger structural class.

Three archive inputs: [the marked tournament observer bank](https://github.com/eliottcassidy2000/math/blob/60db13bb895416597919f4e75f783274a5561858/05-knowledge/results/kaczynski_tournament_universal_marked_observer_first_moment_bank_20261211.md) suggested a single universal experiment instead of one per witness; [three-view ray-field codes](https://github.com/eliottcassidy2000/math/blob/bd6a1e2524aede22b02bd10868b43291ebc006b0/05-knowledge/results/heraclitus_ray_field_three_view_modular_code_universality_20261210.md) suggested explicit named words shared across all comparisons; [Neményi stress samplers and blue cuts](https://github.com/eliottcassidy2000/math/blob/b9e10b2aed1db31280a94815e4e941eea32cb966/05-knowledge/results/nemenyi_moon_blue_cuts_20261127/README.md) suggested retaining survivor classes after a disruptive deletion. Here the survivors are dense type-to-type cuts after deleting all exterior triangles. This is a matrix criterion for a graph-gluing problem, not an arithmetic height comparison or absolute shtuka.

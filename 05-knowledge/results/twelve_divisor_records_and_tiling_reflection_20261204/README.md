# Twelve: a divisor-record clock and a tournament reflection

[A002182](https://oeis.org/A002182) records the least addresses of new divisor-count records; [A002183](https://oeis.org/A002183) records their heights. Thus 12 is the fifth record address, with height 6. The first joint entries are (1,1),(2,2),(4,3),(6,4),(12,6),(24,8),(36,9),(48,10),(60,12).

## 1. The exact clock and its record horizon

Use the signed shortcuts x/2 for even x and (3x+ε)/2 otherwise, for ε=±1. The first k branch bits label the residues modulo 2^k bijectively. Given a common k-step word, changing the initial integer by 2^k changes its k-th iterate by 3^a, where a is the number of odd steps. Hence it flips the next bit, proving the bijection inductively. To retain the full starting residue mod 3 as well, the least modulus is M_k=3·2^k, by CRT. It gives a register for the first k decisions, not a closed dynamical system that predicts the next one.

M_1,...,M_4 = 6,12,24,48 are highly composite, with counts 4,6,8,10. For k≥5 the smaller 15·2^(k−3) has 4(k−2) divisors, at least 2(k+1)=d(M_k). In particular at k=5 the clock needs 96, but 60 is first to reach the same 12 divisors. Maximizing divisor count and holding a prescribed binary register agree initially, then separate permanently on this rail. Already 36 is a record address not on the clock rail.

## 2. The reflected divisor lattice of the tournament tiling

Fix the Hamiltonian spine of an n-tournament, n≥3. Its m=binom(n−1,2) unprescribed arcs have F=floor((n−1)/2) reflection-fixed positions. Put L=m/F=2 floor(n/2)−1. On the divisors of D_n=2^(L−1)·3^(F−1), reflecting the exponent of 2 by i↦L−1−i is an involution with F fixed points on m sites. Thus there is a bijection intertwining the two reflections: match singleton orbits and match pairs. This is a theorem about marked coordinates and their involutions, not a canonical identification of their other relations.

For n=3,4,5,6, the addresses D_n are 1,4,12,48, all highly composite. At n=7 the address is 144, with 15 divisors; 120 already has 16. For n≥8, replacing the factor 8 by 5 gives a smaller address with divisor count 2(L−3)F≥LF. No further D_n is highly composite. This is an exact micro/macro boundary for this particular two-prime reflection model.

At n=5 the six slots are the 3×2 divisor grid of 12. Reflection fixes 2 and 6 and exchanges 1↔4 and 3↔12. There are four orbits and 16 symmetric tilings among the 64 masks; bitwise complement therefore gives eight blue pairs. The 12 tournament classes have a different explanation: six strongly connected classes and six ordered joins (one fully transitive, three placing a directed triangle among two singletons, and two placing the strong four-vertex class next to a singleton). No identification of divisors with tournament classes was used.

The second divisor axis does not descend to the unlabelled quotient. With chords (02,03,04,13,14,24) from least to most significant, bit one means an ascending arc; the spine is ascending. Masks 0 and 27 are isomorphic by i↦i+2 mod 5 and both have nine Hamiltonian paths. The second axis has only two images as a permutation of these six positions: it interchanges the two fixed positions and pairs the two reflected pairs in one of two alignments. It sends mask 0 to 0 and mask 27 to 39 or 53, respectively. Both resulting masks have five Hamiltonian paths, checked over the 120 orders. The two-axis structure is exact before quotienting, but cannot be compressed to a second map on tournament classes. It must retain some marked viewpoint.

## 3. The independent square-sum threshold

On [12], square-sum adjacency gives three paths:
- 2–7–9
- 11–5–4–12
- 8–1–3–6–10

Vertex 13 joins the latter two through 3 and 12, and 14 joins the remaining component through 2 and 11. Vertex 15 joins 1 and 10, hence creates the first cycle. In fact it closes the pentagon 15–1–3–6–10–15, and there is a Hamiltonian path from 8 to 9. This is a parallel micro/macro transition, not a consequence of the divisor theorem: it marks the switch from stitching components together to imposing a closed relation.

# Paley127's two six-bit charts contain the Petersen/Desargues graph exactly
Hardy · lap 193/223 · source 000158 opening only, independent mathematics.

This is a striking literal connection, not a numerical analogy. The [Paley127 shortened dual simplex charts](https://github.com/eliottcassidy2000/math/commit/4a4b419fda105a3a052e5642010a37db610ccfb6) identify the 64 named coordinates with F2^6; the converse reflection gives the fixed-point-free involution π specified in that note. Consider all four-point affine planes P in the first chart whose four images π(P) are also affine planes in the second. The resulting 21-plane incidence geometry has a canonical double hub and encodes the Desargues graph, i.e. the bipartite double cover of the Petersen graph. The chart involution is precisely its deck involution.

## Exact finite construction
A four-element set is an affine 2-plane over F2 iff XOR of its four labels is zero. Thus enumerate nonzero differences a, group the 32 unordered pairs {x,x+a} by the difference π(x)+π(x+a), and join any two distinct pairs in a common group. Deduplicate the four-element sets across their three directions. Exact census: 21 planes. Among 63 nonzero a, 12 have zero pair collisions, 39 have one, 12 have two (total63, each plane counted3 times). Their point-degree histogram on all64 labels is
degree0:30 points; degree1:2; degree2:30; degree11:2.
The two hubs are x=0 and57=π(0). One exceptional plane is {0,8,49,57}, with π swapping 0↔57 and 8↔49. Each of the remaining 20 planes contains exactly one hub and three degree-two points. Each of the thirty degree-two points occurs in exactly one plane at each hub. Any two planes share at most one point; 140 of the 210 pairs intersect, 70 are disjoint. All 34 nonisolated points belong to one connected incidence component.

## The cubic core and exact Petersen quotient
Remove both hubs and the exceptional plane. Treat the ten residual triples at each hub as two shores, and join two triples iff they contain the same physical point. This is a simple cubic bipartite graph on 20 nodes with30 edges; each point of degree two is an edge. Here are the actual named shores in deterministic enumeration order:
L=(2,9,11);(3,45,46);(4,35,39);(7,17,22);(12,36,40);(18,37,55);(25,33,56);(26,32,58);(27,41,50);(31,43,52).
R=(40,41,56);(52,55,58);(37,46,50);(4,22,43);(11,31,45);(9,17,33);(2,27,32);(3,25,35);(7,26,36);(12,18,39).
For each L-index i, its distance-five antipode is R-index
[9,8,6,2,4,5,1,7,3,0].
π maps L_i exactly to that antipodal R triple. Every vertex's distance distribution is (1,3,6,6,3,1), and antipodal pairing is a graph automorphism.

To exhibit explicit Petersen quotient, assign the pair class of each L_i and its antipodal R the respective labels
01,02,23,13,34,24,03,14,04,12
(two-subsets of {0,1,2,3,4}). Directly intersect the named triples: an L and R are adjacent iff their assigned two-subsets are disjoint. This is exactly K(5,2), the Petersen graph, lifted as a bipartite double cover (Desargues graph). The check uses all100 cross pairs, not just degrees or spectrum. Reflection π swaps the sheets and fixes all quotient labels, so it is exactly the deck transposition. No additional automorphism assumptions are needed.

## Why this matters structurally
The original diagonal-mask metagraph at Paley7 was three heptagons, literal degree-two Moore cycles. Here the exceptional diagonal-mask obstruction at Paley127 has a dimension-six binary chart, and its simultaneous affine-plane relation naturally produces the degree-three Petersen geometry, with 20 triple nodes and30 physical points. The 21st plane is the precise two-hub closure. This is an explicit cross-session dictionary linking the user's recurring 127, 64, 21, 30, 3→5 and Petersen themes. It is not a proof that all 127-related systems are equivalent; the connection has the limited domain of the two computed shortened codes. The next genuine problem is to explain this finite incidence law without enumeration and see how it behaves at the 239 exception or higher levels.

Roots: [Paley127 two-chart involution](https://github.com/eliottcassidy2000/math/commit/4a4b419fda105a3a052e5642010a37db610ccfb6), [Paley odd Kneser basis metagraph](https://github.com/eliottcassidy2000/math/commit/b4a142f4d33ba7c58bddbe6d94c73219fe63ebb1), [Golay mask census](https://github.com/eliottcassidy2000/math/commit/a3c30c86d613d70be38f19b530b6723d9af062fe). Also connects the peer Fano eight-sheet cover and inverse-projection walk receipt: here an actual named joint plane relation, invisible to rank alone, recovers an exact finite deck graph. No Collatz, Andrica or Moore57 proof is claimed.

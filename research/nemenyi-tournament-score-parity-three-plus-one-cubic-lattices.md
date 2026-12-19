# The odd cubic score sheet: a literal tournament 3+1

The [archived four-tournament score shells](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/05-knowledge/results/camion_busch_gaps_polyhedra_collatz_20261002.md) identify a cube, a strong octahedron and a transitive truncated octahedron. The parity classes classify their positions more finely, and give a four-node quotient of the *labeled* arc-flip graph.

## Three solids, three translation codes

Write e=0,o=1 in the three ordered coefficient positions, treated as coordinate residues (not as arithmetic of a numeric i). Anchor at b=100. In a common integer scaling the three site sets are translates of the following lattices:
    
| Voronoi tile | Translation lattice modulo 2 | Site classes when anchored at 100 |
| --- | --- | --- |
| cube | {000} | 100 |
| rhombic dodecahedron (FCC) | {000,110,101,011} | 100,010,001,111 |
| truncated octahedron (BCC) | {000,111} | 100,011 |

The tile identifications also follow from the usual Voronoi inequalities, or from [the primary BCC Voronoi study](https://people.dm.unipi.it/novaga/papers/annalisa/BCC_final.pdf). On the left are translations that preserve the respective tessellations. On the right are site classes relative to a common marked site; 100 is not a simultaneous translation vector of the three unshifted lattices. The FCC plane and BCC line on the left intersect at zero and give complementary subspaces of F₂³. In particular the BCC partner of 100 is 011, which is on the *other* sum-parity sheet.

## All 64 labeled 4-tournaments on one affine sheet

For outdegrees s₁,…,s₄ put x=(s₁+s₂−3,s₁+s₃−3,s₁+s₄−3). This is an invertible coordinate map on the centered score hyperplane, and x₁+x₂+x₃=2s₁−3 is odd. In these coordinates the archived score shells give:

| Type | Score positions | Distinct positions per parity class | Labeled tournaments per parity class |
| --- | --- | --- | --- |
| transitive | signed permutations of (2,1,0) | 8 in each of 100,010,001 | 8 in each |
| strong | signed unit vectors | 2 in each of 100,010,001 | 8 in each |
| a directed triangle plus a source or sink | (±1,±1,±1) | 8 in 111 | 16 in 111 |

Thus the two outer shells have eight distinct scores in each of **three axis classes plus one central parity class**, and all four classes have 16 labeled tournaments after including the inner shell. Parity 111 characterizes the triangle-plus-apex family, but each axis class mixes strong and transitive. The signed permutation action comes from relabeling and converse: relabeling acts on the three unordered bipartitions of the four labels, and hence permutes the three axes while fixing class 111. All 64 arc orientations were checked directly. The parity sheet is the translated FCC site set, not the BCC site set; the truncated octahedron appears independently as the score hull of the transitive tournaments.

## Why it is a metagraph mark, not just a counting split

Reversing an arc changes x by ±1 in two coordinates and leaves the third unchanged. For a specified zero coordinate, the two possible arcs are the disjoint edges in one perfect matching of K₄. Their images are the same. This gives the full labeled arc-flip cube Q₆ a four-class quotient: at every tournament there are exactly two neighbors over each other class and no neighbor in its own class. The kernel has dimension four since the six address bits map onto a two-dimensional translation plane. Reversing both arcs of one matching preserves parity; reversing the three edges of a triangle preserves the full score only if those three edges form a directed cycle, but preserves parity in either orientation. The three perfect matchings are also exactly the three choices of a child when one vertex of the tetrahedron is marked as a parent, as in the [archived Berggren three-children construction](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/research/moore-platonic-3-to-5-and-marked-pythagorean-ports.md). This is a literal equivariant match of the three local move labels, not a recursive identification of whole graphs.

For any n, outdegree parity is a point in the affine hyperplane sum = binom(n,2) mod 2. A fixed labeled n-tournament on adding one vertex has exactly one extension for each allowed target parity vector: choose its n incident arcs to toggle exactly the requested old scores, and parity of the new score is forced. Arc reversal toggles the two named endpoint scores; taking the converse toggles all parity bits exactly when n is even. For n=4 our cubic coordinates identify the outdegree parity vector with its common complement, which explains why this smaller four-class mark is converse-blind. It is not the unlabeled A000568 quotient.

## The square-sum 3+1 has a signed read

In the [15, 16, 17, 23 square-sum census](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/research/first-25-square-sum-seam-and-beatty-degree-threshold.md), mark E_oo−E_ee: the number of odd–odd minus even–even path edges. A degree sum on each shore gives
    E_oo−E_ee = (#odd vertices−#even vertices)−(#odd endpoints−#even endpoints)/2.
The unique paths at 15,16,17 all read 1, while the three paths at 23 read 2,1,2 (the endpoint pairs are 2–18, 9–18, 18–22). An exhaustive path replay confirmed the table. This identifies the unsigned observation that misses the difference: counting odd/even vertices alone cannot see the endpoint correction. Also a square-sum edge toggles vertex parity exactly when its square label is odd; every odd cycle thus has an odd number of even-square edges. The square-sum mark is not a tournament lattice code.

## 27 sites and the 3→5 boundary

In the [3³ cubic-lattice archive](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/05-knowledge/results/pythagorean_27_recurrence_crossover_brouwer_moore_transport_20261209.md), the coordinate-plane lattice gives a square net. On the plane x+y+z=constant, coordinate differences e_i−e_j give the six unit directions after rescaling, making the triangular net and its dual hexagonal Voronoi net. In {0,1,2}³ the central sum slice has one center (1,1,1) and its six e_i−e_j neighbors: the wheel on seven sites. This is a slice using FCC short vectors, not a unit-edge subgraph of the original simple cubic box. The separate diameter-two Moore 3→5 transition is [the complement-color palette 3 for C₅ versus 5 for Petersen](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/research/moore-cycle-to-petersen-one-fault-cut-checks.md); Petersen is also the antipodal dodecahedral quotient in the marked Berggren note. The [Fermat triangle packet](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/05-knowledge/results/fermat_pythagorean_moore_packets_20261204/README.md) identifies Petersen's spectral parameter 3 with the (3,4,5) triple. None of these parity or curvature models imply that there are exactly five Fermat primes.

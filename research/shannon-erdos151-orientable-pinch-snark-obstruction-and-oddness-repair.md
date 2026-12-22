# Erdős 151 cubic pinch ribbon: orientability gives a literal snark obstruction

Use the [affine matching-twist Gram theorem](https://github.com/eliottcassidy2000/math/blob/5887c526c08053d67ea3e4106e0250067a8da9db/research/shannon-erdos151-cubic-pinch-matching-twist-gram-petersen-cube.md). This is an abstract fully-pinched cubic triangle-module interface, not a claim that every sewing is physically realizable by a degree-nine minimum obstruction.

Fix arbitrary local cyclic orders of the three incident edges at each vertex v of a connected cubic H. For a pinch edge e=uv, list the two other edges in each local predetermined index order. Let N_v(e)∈{0,1} specify which of the two is the next edge after e in the cyclic order. A twist bit t_e pairs angle index i on one side to i xor t_e on the other. The associated connected closed ribbon surface is orientable iff one can orient the local disks consistently: there are bits p_v satisfying
t_e = 1 xor N_u(e) xor N_v(e) xor p_u xor p_v.
This formula merely says that the next side at one endpoint is paired to the previous side at the other.

Every strict high-face coloring determines a perfect matching M of equal-hearing corners and module majority phases s_v. At a matched edge strict opposition requires s_u xor s_v=1, independently of its twist. At an unmatched edge write d_v(e)=0 if the first of the two other edges is the chosen M edge at v and 1 otherwise. Then strict opposition requires
t_e = 1 xor d_u(e) xor d_v(e) xor s_u xor s_v.
On an orientable ribbon let r_v=s_v xor p_v. Equating these formulas on e outside M gives
r_u xor r_v = a_u(e) xor a_v(e), where a_v(e)=N_v(e) xor d_v(e).
At v, a_v(e)=0 precisely when the chosen M edge is the cyclic successor of e, and 1 otherwise. Of the two complementary edges e,f at v exactly one sees M as successor, so a_v(e) xor a_v(f)=1.

## Theorem: exact orientation obstruction and intersection size

Summing around each component cycle C of H-M gives 0=|C| mod2. Thus if ANY orientable twist admits strict coloring using M, H-M must be a union of even cycles. Equivalently H has a 3-edge-coloring (M one color, alternate the other two around each even complementary cycle). This identifies the genuine snark obstruction, not just same numerical order.

Conversely when H-M consists of k even cycles, the displayed r equations have 2^k assignments. The s bits satisfying all matched edges have 2^(n/2) assignments. Take p=s xor r; the orientation formula then defines the unique orientable twist for that pair. Conversely every orientable twist with that matching arises this way. Global complements of s and p act independently and produce exactly four preimages because H is connected. Consequently
|S_M ∩ Orientable| = 2^(k+n/2-2) if all complementary cycles are even, and 0 otherwise.
In particular there exists some orientable strict-compatible sewing iff H is 3-edge-colorable. This does not say every orientable sewing of a 3-edge-colorable graph is compatible.

For a fixed orientable twist t0, any t∈S_M differs on at least one edge of EVERY odd complementary cycle, by summing the same equality with a discrepancy bit t xor t0 included. Thus the Hamming distance from t0 to the union of S_M is at least the oddness of H (minimum number of odd cycles in a complementary 2-factor, over perfect matchings). This is a correction budget for the strict interface, not a global selector bound. In the usual matched-corner repair model changing one nonmatching twist means allowing its two cross comparisons to be equal instead of opposite; physical shared lower edges may pay less than two as in the square dictionary.

## Exact K3,3, cube and Petersen topology census

For each twist, compute face count as the number of circuit components, chi=n-m+F, and orientability by the p constraints above. Distance is nearest good twist (multi-source BFS on the Boolean cube). The following row entries (total,strict-compatible) are exhaustive; O=orientable genus, N=nonorientable crosscap number.

K3,3: O1 (20,20); O2 (12,0); N1 (6,6); N2 (54,54); N3 (216,72); N4 (204,0). Distances 0,1,2 have counts 152,342,18.

Cube: O0 (1,1); O1 (27,19); O2 (100,24); N1 (12,12); N2 (96,72); N3 (644,396); N4 (1632,372); N5 (1584,0). Distances 0,1,2: 896,2858,342.

Petersen: O1 (20,0); O2 (332,0); O3 (160,0); N1 (2,0); N2 (60,0); N3 (950,30); N4 (5220,350); N5 (13832,1080); N6 (12192,1392). EVERY orientable twist is at distance exactly two. The analytic lower bound is two, since every Petersen perfect matching leaves two 5-cycles; the exhaustive upper bound matches it (all 512 orientable twists lie in layer two). All-twist distance histogram 0,1,2,3: 2852,19280,10412,224.

The first two graphs are bipartite so all ribbon circuits are even, yet their genus/phase obstructions are real; Petersen's orientable failure is forced by the complementary odd cycles and is a literal degree-three Moore/snark distinction.

Implementation: use the complete sewing enumeration in the linked Gram article to collect all admitted words into a set. Breadth-first search from those words by flipping one twist bit gives the distances. Count faces with the same angle-cycle traversal. For orientability propagate p over H with increment t_e xor 1 xor N_u(e) xor N_v(e), rejecting inconsistent cycles. This is exact enumeration of 512/4096/32768 twists, not random testing.

Scope: the topology and oddness obstruction apply to strict high-only protection on the named abstract ribbon. Actual lower-page corrections and physical host constraints remain necessary. No unrestricted #151 proof is claimed.

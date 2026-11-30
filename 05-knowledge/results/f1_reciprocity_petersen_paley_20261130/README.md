# A nested 3/4 and 10/11 reciprocity chart, and the Moore cut criterion

2026-11-30. The two gap addresses are {3,10} under (H−1)/2, and {4,11} under (H+1)/2. [The prior seam calculation](../chanpak_cech_perfect_seams_20261122/GAP-BOUNDARIES.md) separates this coordinate shift from tournament realizability; [the earlier port calculation](../../../session211/square-sum-port-bridge/PROOF.md) explicitly rules out transporting all square-sum path counts by that scalar. The point here is to make the four numbers actual **orders** in one marked arithmetic construction, then ask what it can and cannot preserve. These are not the same four numbers as path counts. In the old address line, 3→10 is the affine map t↦3t+1 induced by multiplication of H by 3, while 4 and 11 also form the 3x−1 loop with the steps 4→11→32→16→8→4. Neither arithmetic operation constructs the arrows below.

## 1. The F₁ ground set and the Paley host

Use the \(\mathbb F_1\)-facing combinatorial interpretation: coordinate two-planes on a set of m coordinates are just its two-subsets, i.e. the \(q\to1\) specialization of the Gaussian binomial \({m\brack 2}_q\). This is a precise finite-set operation, not a literal field or a claim about every F₁ formalism. It extends the [old nested-coordinate viewpoint](../ports_owners_f1_20261025/README.md) but does not identify a cyclic tournament with the [transitive multiplicative unit](../residues_monoid_tower_tree_20261116/MONOID.md).

Take the ground pentagon Z/5. Its ten pairs are the vertices of the Petersen graph, with disjointness as its edge predicate. The two pentagons in this graph are

    A_i={i−1,i+1}  with Petersen steps ±1,
    B_i={i−2,i+2}  with Petersen steps ±2,

with the matching A_i—B_i. The arithmetic host is Paley(11) on F₁₁, with x→y when y−x is a nonzero square; take the distinguished added point 0. On the ten nonzero points put \(R_i=3^i\) and \(N_i=-R_i\) modulo 11. Multiplication by 3 rotates both pentagons.

A preferred marking is \(A_i\mapsto R_i,\ B_i\mapsto N_{i+2}\). Its labelled chart in lexicographic two-subset order is

    (10,3,4,7,8,9,1,2,5,6).

The ground triple {0,1,3} gives the three pair-points {10,4,9}; they support the directed triangle 10→4→9→10. On adjoining the **same root 0** that takes the ten-vertex host to eleven, this triangle becomes the strong four-vertex tournament: 0 beats 4 and 9 and loses to 10. There is a literal nested square of induced tournaments:

    C₃ on pairs of {0,1,3}  ⊂  punctured Paley(11)
                  + root 0           + root 0
    strong T₄              ⊂  Paley(11).

The two horizontal inclusions come from one ground-set inclusion; the vertical inclusions use one actual root. Ordinary Hamilton-path totals are respectively (3,15745) and (5,95095), by subset path DP in the replay. The numbers 7 and 21 are not among those four totals.

There are exactly ten Petersen supports invariant under multiplication by 3 inside the punctured host. In each size-five orbit a cubic invariant graph can have either no internal edges or one of the two pentagon steps. The induced internal degrees are equal because the cross-degree is equal on both shores. No internal edges would make the graph bipartite, so each shore is a pentagon with one cross matching; using the same step on both shores creates 4-cycles. The steps must therefore differ, and there are five equivariant matchings. All ten orientations inherited from the host have 20 directed Petersen wedges (every vertex has marked degree-out one or two). Index them by the step s on the R orbit and the matching R_i—N_{i+j}.

| step s / shift j | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| 1 | 10 | 10 | **15** | 5 | 15 |
| 2 | 10 | 15 | 5 | **15** | 10 |

Entries count directed Petersen wedges whose third tournament arrow closes a cycle. The two bold charts, exchanged by negation and full converse, are exactly the maximum entries that also contain an induced directed triangle coming from three pairs of a single ground triple. In each bold chart one rotation orbit of five such triples is cyclic; neither non-bold maximum has any. Thus the preferred chart is unique up to converse **under the stated symmetry, closure, and nesting tests**. The naive antipodal matching j=0 only closes 10.

The puncture also retains a spectral signature. If \(S_{xy}=\chi(y-x)\) on the ten nonzero points and \(c_x=\chi(x)\), then \(S1=c\), \(Sc=-1\), and \(S^2=-11I+J+cc^\top\). These follow from the full Paley identity \(S_{11}^2=J-11I\), using \(\sum_t\chi(t(t-1))=-1\) (count the split hyperbola), and deleting the root. Hence the skew characteristic polynomial is \((t²+1)(t²+11)^4\). This is the near-orthogonality criterion, in contrast to the marked-Petersen closure criterion below. See the original [Reid–Brown skew-Hadamard equivalence](https://www.sciencedirect.com/science/article/pii/0097316572900982) and [spectral puncture work of Nozaki and Suda](https://arxiv.org/abs/1202.5374) for context.

## 2. A local cut theorem for sharp Moore markings

**Theorem (fixed-complement cut criterion).** Let G be any triangle-free simple graph and fix tournament arrows on its nonedges. Orient its remaining edges. A *sharp* orientation means every vertex is balanced (indegree and outdegree differ by at most one in G) and every directed G-wedge closes cyclically in the tournament. For a vertex v, read the fixed tournament on its G-neighbors. An allowed local state is exactly an ordinal cut of that tournament after either floor(deg(v)/2) or ceil(deg(v)/2) vertices in its strong-component order: the earlier shore points from v, and the later shore points into v.

**Proof.** If designated outgoing neighbors are O and incoming neighbors I, the wedge through v closes for all pairs precisely when O→I in the fixed tournament. Such a cut cannot split a strong component and must be an initial segment of the ordered components. The two balanced cut ranks coincide for even degree. For odd degree they are consecutive, so if both are available they differ by just one singleton component. After discarding vertices with no cut, each vertex forces all of its incident directions except possibly the contact to this one singleton. If an edge's two ends force contradictory orientations there is no solution. Otherwise the choices are exactly a cube on those edges unforced at **both** ends. They form a matching, because each vertex has at most one unforced contact. All these conditions are necessary and sufficient. No spectral assumption is used.

For cubic graphs, a cyclic neighborhood rules out sharpness. A transitive neighborhood makes v point to its source and receive from its sink; only its middle may toggle. This is the obstruction in the nested chart: the three pair-points of the ground triple are the entire Petersen neighborhood of the complementary two-subset. Their directed triangle cannot coexist with full sharp closure **on that marking**, even if one may change arbitrarily many other arrows. One has to sacrifice at least one arc of the literal 3/4 seed or change the marking.

The same theorem applies on the thin set model \(KG(2k+1,k)\), where a neighbor is a k-subset of the complementary (k+1)-set, and on an actual Moore support. Degree 7 calls for cuts after 3 or 4; degree 57 calls for cuts after 28 or 29. In particular a strongly connected neighborhood is fatal in a proposed *fixed complementary tournament*, and variable marked signs cannot be independently assigned on neighboring marked edges. This does **not** restrict existence of a degree-57 graph without that extra tournament data. Physical independence of the free edge positions also need not make their integer Hamilton-path effects additive.

## 3. Exactly how far the two ten-vertex structures are apart

**Finite exact.** Across all 30,240 labelled Petersen supports on the punctured Paley tournament, the largest closed-wedge count is **16**, attained on 20 supports (two size-ten orbits under multiplication by F₁₁×, where a nonsquare reverses the tournament). No invariant support reaches 16: the equivariant maximum is 15. With the Petersen edges held fixed, the exact distance to sharpness is **four tournament arc flips**. Each bad wedge forces its particular complementary arrow to reverse, and no two different centers have the same unordered pair of endpoints, by girth five. A witness, again in lexicographic order:

    support chart (1,2,3,4,10,6,8,5,9,7)
    four new arrows 5→7, 6→8, 8→10, 8→4.

The same distance **four** holds when one can flip marked edges too. For any support and any candidate set of k marked flips, orient them, reject if not balanced (20 directed wedges), and add the number of forced complementary replacements. The replay checks all marked sets with k≤3 on every support and finds no total below 4; k≥4 cannot improve it. The twenty repairs at distance four with unchanged marked orientations give ten counts 12653 and ten counts 15349. None has a ±2 move by one unforced complementary arc alone. This is narrower than the prior [sharp Petersen +2 constructions](../moore_square_trades_20261129/PETERSEN-SPECTRUM.md), not an exclusion of their moves.

The dual experiment is to freeze the Paley **complementary** arcs. Exactly 22 supports pass the cut criterion. Two have no free marked edge and need five marked flips; ten require seven and have two free marked edges; ten require seven and have three. None of the resulting marked-cube edges changes H by two. There is also an all-orders divisibility argument for the restricted equivariant search: any nontrivial automorphism of order five acts freely on Hamilton paths, so a fivefold-symmetric tournament's odd H is a multiple of five. Two such endpoints cannot differ by two.

**Enumeration certificate.** Every labelled support arises from a bijection of the ten two-subsets to the ten field sites. For a free labelling modulo S₅, put the site 1 at {0,1}, put the smallest-labelled neighbor there at {2,3}, then require labels {0,4}<{1,4} and {0,2}<{0,3}. These inequalities select uniquely among the remaining independent swaps (0 1) and (2 3). This gives 30,240 charts. The closure test uses only three contacts and the three complementary arrow bits at each vertex; the independent contact-count proof makes the search stopping depth rigorous. Run `node replay.js` for the finite certificates. For comparison the 4-vertex restriction counts in the order (transitive, source+C₃, C₃+sink, strong) are (20,20,20,60) through the marked root in Paley(11), and (35,35,35,105) without it. The four-class theorem itself is not being inferred from quadratic reciprocity.

## 4. Two true senses of reciprocity, and the failure of a naive transfer

Paley(11) uses the nonsquare −1 at a *single* prime to make differences antisymmetric. The [older prime-tournament result](../analogy_reduction_atlas_20261025/QR_TOURNAMENT.md) uses reciprocity between *two* primes \(p,q\equiv3\bmod4\). Here is an explicit way to connect them: the list

    (3,11,19,59,83,107,1459,3259,11587,14831,20347)

in field-site order 0,…,10 realizes all arrows of Paley(11) by p→q iff (p/q)=+1. In particular the nested square also lives among actual primes. Greedily choose a new prime 3 mod 4 with the prescribed Legendre signs against the earlier primes; CRT and Dirichlet give a continuation, and the replay checks the explicit list. The first four 3 mod 4 primes (3,7,11,19) also form the strong T₄ with H=5, but do not by themselves specify which macro chart to use.

Allowing 1 mod 4 primes instead gives a genuinely different binary matrix. For the first four odd primes (3,5,7,11), the three 3 mod 4 sites form a directed triangle, but 5 is reciprocal with all three: just one double pair, two missing pairs. This graph has **2**, not an odd number of spanning directed paths. More generally a fully reciprocal apex at a directed triangle with r double contacts has exactly r(r+1) paths: 2r endpoint paths and two splits for each of the binom(r,2) oriented core arcs between two double contacts. Thus reciprocity picks out a parity difference even at four sites; it does not manufacture four isomorphism classes. This is a test case for the [recent odd-binary defect classifier](../odd_binary_matrix_defect_polygon_20261130/).

The address relation \((3,10)\mapsto(4,11)\) is exact as an additive coordinate choice, and the nested field/Petersen chart gives a different exact realization of the same address pattern as orders. But the cyclic-neighborhood obstruction explains why this particular microscopic seed cannot be transported into a perfectly closed macro marking. Neither that obstruction nor the two near-Paley repair heights gives a new global restriction on the Chan–Pak spectrum.

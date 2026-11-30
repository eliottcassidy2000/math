# Moore graphs as recursive tournament encodings: pentagon ports and Petersen quotients

2026-11-30. **PROVED:** the signed-owner encoder for any ordered graph, the matching-and-affine criterion for an equitable pentagon construction, its symmetry obstruction, the signed second level for nested Petersen fibres, and a classification of three two-valued quotient templates. **CONDITIONAL:** every statement about an actual degree-57 graph. None of these reductions asserts its existence.

## 1. Different tournament views retain different information

The [previous metagraph journey](../metagraph_gate_journey_exponential_shell_20261130/README.md) found a recursion on mirror pairs: the first blue move recurs on their owner tournament, but later moves need signs as well. The table below uses that distinction. Compare the [older observer/compression contracts](../moore57_compact_blue_routes_20261124/README.md) and the [125-label affine panels](../moore_125_affine_panels_and_nemenyi_inverse_20261127/README.md).

| Encoding | What is on the tournament arrow | What has to be kept |
|---|---|---|
| Full ordered spine, \(n\) vertices | For \(i<j\), reverse the forward arc iff \(ij\) is a graph edge | The order to decode; if consecutive vertices are nonedges it is an actual marked Hamiltonian tiling |
| Separate observer, \(2n\) vertices | A cross arc tests adjacency or equality; opposite internal orders supply the chart | Source/observer role, or the previous unmarked recovery gadgets |
| **Transitive owner fold**, \(2n\) vertices | Between two mate pairs, graph adjacency selects *which* member of the earlier pair dominates both later members | The graph is the owner sign, not the owner arrow; the fold can be recovered up to equivalent choices even unmarked |
| Root/branch chart | Within or across branch blocks, reverse arrows only at the actual Moore contacts | Keep the root, branch membership and actual matching permutations to reconstruct the graph; the coarse branch graph alone is complete |
| Recursive quotient plus transport | On the cells, orient backward for a nonzero cross channel, and keep the matchings or weighted cross counts with it | A small marked tournament carries the coarse skeleton, not the missing fibre data |
| Marked odd-cycle conflict construction | Directed marked cycles stand for vertices, with disjointness standing for graph edges | The marks are essential. In girth five the packing read at weight 2 is \(1+2n+4|E|\), not generally ordinary Hamiltonian paths. [Marked compiler](../tournament_marked_gluing_language_20261129/README.md) |

For the first row, Dirac's theorem gives a complement Hamilton cycle when \(d\ge3\), since the complement has minimum degree \(n-1-d\ge n/2\) at \(n=d^2+1\); the pentagon complement is another pentagon. Different reference orders can give different tournament classes. In that marked chart, blue reflection of the spine is equivalent to the graph admitting the indicated ordering reversal. This requirement can be avoided by the doubled fold.

**An unmarked-decodable blue encoder.** Give graph vertex \(i\) a pair \((i^+,i^-)\), with \(i^+\to i^-\). For \(i<j\), let \(i^+\) dominate both of \(j\)'s sites if \(ij\) is a nonedge, and \(i^-\) dominate them if it is an edge. The other member loses to both. The map \(\rho\) exchanging mates reverses every arrow. The owner tournament is transitive, and each \(i\) can choose the required representative to point to the next pair regardless of that pair's chosen representative. Choose the winner at the final pair, then append the reflected reverse. This is always a blue Hamiltonian frame, without assuming any automorphism of the graph. The owner order, the mate winners and the dominant members decode the ordered graph. Any two involutory anti-automorphisms of a self-converse tournament are conjugate by an automorphism: the extended group has twice odd order, so use Sylow 2 conjugacy, composing the conjugator with the first involution if necessary. Thus the marked decoder is independent up to isomorphism of which anti-involution is chosen on a tournament in the image. This does not assert that the resulting node lies in the blue component of the transitive node at every order.

Grouping ordered graph vertices first by coarse cell and then by child address turns the sign board into a nested matrix of exactly the cell adjacency blocks. In particular a five-by-five affine matching block needs only a slope and an intercept, in contrast to arbitrary choices of twenty-five arrow signs. Ordinary lexicographic graph substitution, with complete joins between nontrivial cells, is not the right recursion: a complete join between two cells of size at least two creates a four-cycle.

## 2. Real two-level controls and the exact pentagon recursion

[Hafner's affine description](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v11i1r77/pdf/) gives the Hoffman–Singleton graph on five pentagons and five pentagrams. In cyclic coordinates each local graph is a pentagon; the cross matches become \(y'=3(x+ij)\) after rescaling the pentagram coordinate (and reindexing one family if using the opposite convention). Any left/right pair gives a Petersen graph. Pairing equal indices gives a partition into five disjoint Petersens, and each pair of these has a perfect matching across it: every left site has one contact in the other group's right pentagon and vice versa. Hence the two nested quotient skeletons are \(K_{5,5}\) on ten pentagons and \(K_5\) on five Petersens. The Petersen itself has two pentagon cells and quotient \(K_2\). These quotient observations, and the larger feasible parameter sets in the next paragraph, are already recorded by [Martin, *Completely Regular Codes*, §6](https://users.wpi.edu/~martin/RESEARCH/busan.pdf). The exact affine and fold constraints below refine them.

In any Moore graph, a vertex outside an induced diameter-two Moore cell has at most one neighbor in it. Two neighbors either are adjacent (a triangle) or share their unique intermediate vertex inside the cell (a square). Thus in an **equitable** partition into copies of a smaller Moore graph of degree \(r\), nonzero links are perfect matchings. Put \(s=r^2+1\), and let \(C\) be the adjacency of the simple cell graph. The quotient of the full adjacency \(A\) is \(rI+C\). The identity \(A^2+A-(d-1)I=J\) restricts to cell constants with \(sJ\) on the right. Hence the cell graph has degree \(d-r\), adjacent common-neighbor count \(r(r-2)\), and nonadjacent common-neighbor count \(s\), when those pairs exist. For \(d=57\) and \(r=2,3,7\) these parameters respectively are
\[
(650,55,0,5),\quad(325,54,3,10),\quad(65,50,35,50).
\]
The last is impossible: nonadjacent vertices would have identical neighborhoods (\(\mu=k=50\)), yielding a complete multipartite graph with parts of size 15, but 15 does not divide 65. This excludes an equitable decomposition into 65 Hoffman–Singleton fibres, not a non-equitable partition or an induced Hoffman–Singleton subgraph.

**Exact affine test.** In an equitable pentagon partition label each child cycle by \(\mathbb F_5\) with local steps \(\pm1\). Every cross matching must send child edges to child nonedges (else the matching plus the two inner edges gives a square). There are five edges and five nonedges, so the matching is an isomorphism to the complement cycle. The only such permutations are
\[
 f_{ij}(x)=a_{ij}x+b_{ij},\qquad a_{ij}\in\{2,3\},\qquad f_{ji}=f_{ij}^{-1}.
\]
Indeed a choice of the image of 0 and its first step \(\pm2\) determines the rest of the cycle order.

For any \((650,55,0,5)\) cell graph, these local maps yield a degree-57 Moore graph **if and only if** at each nonadjacent pair \(i,j\) the five two-step maps \(f_{kj}\circ f_{ik}\), over its common cells \(k\), have **one common slope and five distinct intercepts**. This is a finite constraint grammar, not an existence claim. Necessity: for each input \(x\), the five images must be disjoint; two affine maps with unequal slopes always agree on some \(x\). Sufficiency: within a cell the pentagon already provides the unique edge or two-step route, with none possible through an outside match. At adjacent cells there is no common third cell. The single directly matched endpoint and the four endpoints from two steps involving one internal edge exhaust the five, because the matching exchanges edges and nonedges. At nonadjacent cells the affine condition gives one and only one route to every endpoint. This verifies the entire Moore equation entrywise.

**What shape must the recursion depart from?** All slopes around a four-cycle of the cell graph have product 1 (equate its two path slopes). But a bipartite cell graph with positive \(\mu\) must be complete bipartite, since a missing cross edge has no common neighbor. A 55-regular complete bipartite graph has 110 sites, not 650. Thus no exact copy of the bipartite Hoffman–Singleton panel logic works for this pentagon grammar.

In fact such a hypothetical lift has **no nontrivial automorphism fixing every pentagon cell setwise**. On a pentagon the restriction must be \(x\mapsto \epsilon_i x+t_i\) with \(\epsilon_i=\pm1\). Matching compatibility makes \(\epsilon_i\) constant along the connected cell graph. For \(\epsilon=1\), translations transport by \(t_j=a_{ij}t_i\); a nonzero translation would require product 1 on every loop. A nonbipartite cell graph has an odd cycle, whose product of nonsquare slopes is nonsquare and not 1. For \(\epsilon=-1\), transporting \(t_i\) along each two-step map of slope \(a\) and intercept \(b\) instead requires \(t_j=a t_i+2b\). Two of the five distinct intercepts are enough for a contradiction. Thus the proposed repetition has affine local rules but not a common vertical symmetry.

### A second nested level, if both partitions exist

Suppose the pentagon partition also refines an equitable Petersen partition. Each Petersen consists of two pentagon cells; on the fine cell graph \(C_{650}\) they are connected by one edge. Each edge of the coarser graph \(C_{325}\) lifts to a parallel or crossed pair of edges between the two subcells. Store this by a sign \(S_{ij}=+1,-1\), with zero on nonedges and diagonal. On the antisymmetric subspace between the two subcells the fine adjacency is \(S-I\): an internal pair edge acts as \(-1\). The fine restricted eigenvalues are \(5,-10\) (shift the Moore eigenvalues \(7,-8\) by the internal degree 2). Thus
\[
 S^2+3S-54I=0 .
\]
On a coarse adjacent pair the three common-neighbor products must all be opposite the direct sign, so every coarse triangle has sign product \(-1\). On a nonadjacent pair the ten products split exactly five and five. This is the binary layer above the five-sheet affine test; imposing only the unsigned neighbourhood counts would miss both constraints.

## 3. A different fractal: can a small Moore graph be the *instruction sheet*?

Instead of using a small Moore graph as each fibre, let a small Moore graph \(H\) prescribe the **cross valencies** of an equitable equal-cell partition. For \(k=|H|\), \(s=3250/k\), and internal valency \(a\), use \(b\) external neighbors to every adjacent cell and \(c\) to every nonadjacent cell. Then
\[
 Q=(a-c)I+(b-c)A_H+cJ,\qquad Q^2+Q-56I=sJ,\qquad Q\mathbf1=57\mathbf1.
\]
On the centered subspace its eigenvalues must be \(7\) or \(-8\). If \(b\ne c\), the two eigenvalues of the small Moore graph must map to these two, so \(|b-c|\) times the old eigenvalue gap equals 15. For the pentagon that gap is irrational, giving no solution. For Hoffman–Singleton it is 5; the two possible shifts give \(c=35/50\) or \(80/50\), neither integral. For Petersen the gap is 3; the shifts give \(c=4\) or \(75/10\). The **only nonconstant template** among the three is therefore
\[
 \boxed{Q=2I+5A_{\rm Petersen}+4J}
\]
on **ten cells of size 325**. A site needs six neighbors in its own cell, nine in each adjacent Petersen cell, and four in each nonadjacent cell. The quotient really passes the whole matrix equation, as one can verify by the Petersen identity, and mod 2 it is exactly Petersen adjacency. This is a candidate arithmetic instruction sheet, not completed 325-site cells or cross links. It immediately excludes any further refinement into \(t>1\) equal child slots that broadcasts uniformly across all children of each remote cell: \(t\) would divide both 9 and 4. The next level needs unequal or matched routing.

For completeness the constant cross cases surviving the quotient equation are \((a,c)=(5,13),(17,10)\) at \(k=5\), \((12,5)\) at \(k=10\), and \((8,1)\) at \(k=50\). Even the latter is impossible as a full graph: every 65-site cell would be 8-regular with girth at least five, saturating the radius-two bound and hence itself a degree-8 Moore graph. Its centered eigenvalues would be \((-1\pm\sqrt{29})/2\) with equal multiplicity 32, contradicting trace zero. This only rules out that class of constant or Hoffman–Singleton-dependent refinements, not arbitrary 50-cell quotients.

## Reproduction and next test

Run python3 replay.py or python3 -O replay.py. The replay constructs the known graphs from literal matches, checks the Moore identity, decodes the folded tournaments, tests the affine two-step witnesses at Petersen and Hoffman–Singleton sizes, and checks every integral coarse quotient candidate in the three templates. The next noncircular construction test is a single candidate skeleton with real transports: either an outer pentagon-cell graph with slopes flat on every square and the five intercepts simultaneously distinct, or a Petersen \(9/4\) quotient with **nonuniform** child traffic. A recursive tournament orientation can represent either constraint exactly, but neither constraint should be replaced by an equality of Hamiltonian totals or treated as already solved.

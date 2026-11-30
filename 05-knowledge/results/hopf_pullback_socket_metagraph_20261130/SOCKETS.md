# The 15 torsion rows give 87 sockets and need one boundary socket

## Which ranks enter the two sums?

**CITED inputs; PROVED arithmetic.** For each of [Mazur's fifteen rational torsion groups](https://www.numdam.org/item/PMIHES_1977__47__33_0/), let \(h_T\) be the height exponent in the historical [Park–Poonen–Voight–Wood table, §8.3, p. 23](https://math.mit.edu/~poonen/papers/bounded-ranks.pdf#page=23). Their heuristic rank threshold is \(b_T=1+\lfloor24h_T\rfloor\). The paper predicts finiteness above the indicated threshold. The thresholds and the lower bounds in the neighboring column play different roles; the [prior torsion study](../torsion_thresholds_square_sum_20261129/README.md) also records a later family exceeding one of the original predictions infinitely often.

Give row \(T\) one socket for each integer \(j\) in \([-12h_T,12h_T]\). This is a specified combinatorial use of the exponents. Its capacity
\[
              d_T=1+2\lfloor12h_T\rfloor
\]
is the largest odd integer at most \(b_T\). Reflection sends \(j\) to \(-j\). Writing \(C_m=\mathbb Z/m\mathbb Z\), the exact census is

| Capacity | Torsion groups | Number | Total sockets |
|---:|---|---:|---:|
| 1 | \(C_9,C_{10},C_{12},C_2\times C_8\) | 4 | 4 |
| 3 | \(C_7,C_8,C_2\times C_6\) | 3 | 9 |
| 5 | \(C_5,C_6,C_2\times C_4\) | 3 | 15 |
| 7 | \(C_4\) | 1 | 7 |
| 9 | \(C_3,C_2\times C_2\) | 2 | 18 |
| 13 | \(C_2\) | 1 | 13 |
| 21 | \(C_1\) | 1 | 21 |

The total over the fifteen rows is **87**. The total over the seven distinct capacities is **59**. The historical heuristic threshold column itself gives **91** over the rows and **60** over distinct thresholds; its smallest value is 2. The odd capacities also happen to agree with the historical lower-bound column in those four smallest rows. Both 87 and 59 require one additional endpoint to admit a perfect matching. With one distinguished boundary vertex of degree one the resulting boards have respectively 16 vertices, 88 sockets, 44 edges and 8 vertices, 60 sockets, 30 edges. The boundary vertex has no assigned torsion group. The second list also occurs verbatim as the odd speed set in [THM-4079, antipodal outlier absorption, §5](../../../01-canon/theorems/THM-4079-lrc14-antipodal-outlier-absorption-and-adaptive-clock.md), where its individual speeds enter interval tests.

## Classifying and projecting the generic pairings

Start with named vertices and individually labeled sockets of odd degrees \(d_i\). Write \(s=\sum d_i\). A perfect matching exists precisely when the vertex count is even. All two-colored pairings are allowed, including loops and parallel edges. The number is \((s-1)!!\,2^{s/2}\). Upon forgetting socket labels one obtains exactly the symmetric arrays of nonnegative multiplicities of blue and black edges having the designated vertex degrees, with a loop contributing twice. The [inherited matching theorem](../compatible_elliptic_copies_odd_socket_20261130/README.md#2-what-all-odd-socket-boards-have-in-common) gives the exact number of labeled lifts for every array. For a fixed underlying graph with \(e\) distinct edges and \(v\) vertices there are \(2^e\) colorings. If colors are instead read as transition signs of a double cover, a change of sheet labels independently at each vertex adds a cut. Up to such changes the number of covers over the fixed graph is \(2^{e-v+c}\), with \(c\) connected components. Indeed the vertex-to-edge coboundary has kernel consisting of constants on components. This interpretation is an additional choice of what color means.

For **named vertices and indistinguishable sockets**, the two boards have respectively **178,056,210,161,987,755,090,876,017,520,128** and **306,064,180,108,448** distinct colored multigraphs, allowing loops. To count, delete the first vertex, choosing \(k_j\) edges going to each other vertex and \(l\) loops, with \(2l+\sum k_j=d_1\). Each choice has \((l+1)\prod_j(k_j+1)\) color splittings. Recur on the remaining degrees \(d_j-k_j\), keeping the other vertices individually named. Sorting a residual list for memoization uses the equality of these counts after relabeling. More generally, to forget vertex names too, average over the permutations preserving degrees and any designated boundary mark. For each permutation, take its orbits \(O\) on vertex pairs including loops. The number it fixes is the coefficient of \(\prod_i x_i^{d_i}\) in \(\prod_O(1-\prod_{\{i,j\}\in O}x_ix_j)^{-2}\), since the two multiplicities must be constant on each orbit. This specifies the unlabeled enumeration at every degree sequence.

**Sharp loopless realizations.** With the fifteen groups and boundary the least possible maximum edge multiplicity is **two**. With one group per tier and the boundary it rises to **five**. For the first lower bound, degree 21 exceeds the 15 available other vertices. For the second, the three largest degrees sum to 43 and the other five sum to 17, so the three internal pairs must carry at least \((43-17)/2=13\) edges. Some pair has at least five. The checker supplies loopless adjacency matrices attaining both bounds. Thus merging down to one representative per tier creates a genuine extra demand for parallel lines.

**PROVED projection from the 88-socket family onto the 60-socket family.** Retain one group per capacity and the boundary vertex. Removing the eight other groups deletes 28 sockets. Fix any auxiliary matching of those 28 sockets and give its edges sign zero. In the union of a full matching with the auxiliary edges, every component meeting retained sockets is a path with two retained ends. Pair its ends and color the new edge by the sum of its edge colors modulo two. Discard disjoint cycles. The count of extensions of any given colored matching on 60 sockets is exactly
\[
                    2^{14}\,\frac{87!!}{59!!}.
\]
To see this, eliminate one fixed pair at a time. Restoring two sockets to a diagram of \(s-2\) sockets either makes a closed two-edge component (two color choices), or cuts one of its \((s-2)/2\) edges to install the new sockets (two orders and two compatible colors). The fiber of this step has size \(2(s-1)\). Iteration shows the uniform measure projects to the uniform measure for *any* choice of auxiliary matching. More precisely, weighting a discarded cycle of sign zero by \(u\) and sign one by \(v\) gives the extension polynomial \(\prod_{i=1}^{14}[2(58+2i)+u+v]\) for every target. Each discarded cycle closes at just one elimination step.

The deterministic projection uses the extra pairing. Even if the surplus vertices are named, it cannot be chosen equivariantly from the degrees alone under arbitrary socket permutations. The nine sockets of the surplus nine-vertex have no invariant pairing under their full symmetric group: an outside partner would have to be assigned to all nine, and an inside partner cannot be fixed by the stabilizer of a socket. An alternative intrinsic to the degree data is to average over the choices of auxiliary matching and of representatives of the repeated capacities.

**Reflection.** For the integer-interval construction the number of individually fixed sockets is \(F\), one per vertex. Put \(b=(s-F)/2\). In an equivariant matching for which no socket pairs with its own reflection, the fixed sockets pair, and the reflection pairs form another perfect matching with two possible alignments per edge. Color the former blue and the latter black. All blue degrees are one. For the 88 board \((F,b)=(16,36)\); for the 60 board they are \((8,26)\). This gives respectively \(15!!\,35!!\,2^{18}\) and \(7!!\,25!!\,2^{13}\) labeled matchings. One can project within this more restrictive class: match the removed eight fixed sockets and ten reflection pairs in an admissible auxiliary diagram. Trace paths separately on the fixed sockets and on the pairs, transporting their binary alignments. Every retained equivariant matching has precisely \((15!!/7!!)(35!!/25!!)2^5\) lifts. This follows from transitivity of relabeling on retained equivariant matchings, extended by the identity on removed sockets, and the two displayed totals.

## A comparison model on the exact same path coordinates at every size

For a reference path on \(n\ge3\) vertices there are \(m=\binom{n-1}{2}\) free chord comparisons, so the word space is \(V=\mathbb F_2^m\). Keep the reversal \(\tau\) of chord positions, the partner \(x\mapsto x+\mathbf1\), and color a matching line blue precisely when its words are fixed by \(\tau\). Use any decomposition of the *coordinates* into nonempty reversal-stable blocks. In each block remember only whether its vector is zero. These fibers are exactly the orbits of the product of the general linear groups on the blocks, and their sizes are products of odd numbers \(2^{b_i}-1\) over the nonzero blocks. This alternative is available at the same \(n\) with the same individual presentations and involutions as the tournament.

In a block of dimension \(b\), the matrix of ordered incidences between zero and nonzero states under complement is
\[
 M_b=\begin{pmatrix}0&1\\1&2^b-2\end{pmatrix}.
\]
Of the nonzero vectors only \(\mathbf1\) lands at zero. Independence gives the tensor product \(\bigotimes_i M_{b_i}\) for the whole graph; a diagonal entry counts loops twice. On blue sockets replace each \(b_i\) by the number of reversal-orbits of its coordinates, the dimension of the fixed subspace. Subtracting gives the black incidences. Thus these comparison graphs are known exactly at every size. With a single block their two degrees are 1 and \(2^m-1\). At \(n=5\) the singleton ends at a degree-63 vertex with 15 blue sockets. In the tournament metagraph the transitive singleton ends at a degree-9 vertex with three blue sockets. The distinction is the equivalence on presentations: changes of basis within a binary space versus re-encoding along valid Hamilton paths. [Actual tournament characterization](TOURNAMENTS.md)

## When a torsion group itself supplies the sockets

There is also an intrinsic elliptic construction independent of heuristic ranks. On a finite rational torsion group \(G\), use reflection \(P\mapsto-P\) and pairing \(P\mapsto P+t\). These commute and give a matching without a reversed line precisely when \(t\) is a nonzero element of \(G[2]\setminus 2G\). Indeed a reversed line is a solution of \(2P=t\). This criterion holds for seven of Mazur's types: \(C_2,C_6,C_{10}\) and all four products \(C_2\times C_{2m}\). There are 13 admissible choices of \(t\) summed across one representative per group, and exactly one automorphism orbit of choices in each of the seven groups. For products with equal elementary 2-primary factors the linear action permutes the three choices; for \(C_2\times C_{2^a}\), \(a>1\), the two eligible elements differ by the divisible involution and are interchanged by a shear. Odd-order groups have no nonzero involution, and \(C_4,C_8,C_{12}\) have only a divisible one. Using cosets of the odd-order subgroup as vertices gives equal odd degrees at every vertex; the pairing exchanges cosets.

For a split cubic \(E:y^2=\prod(x-e_i)\) and \(t=(e_i,0)\), the actual action on the quotient by sign is
\[
 x(P+t)= e_i + \frac{(e_i-e_j)(e_i-e_k)}{x(P)-e_i}.
\]
The chord-and-tangent formula proves this for a generic point and hence as a rational identity. Its Möbius transformation swaps branch values \(\infty,e_i\) and swaps \(e_j,e_k\). This permutation preserves the cross-ratio up to relabeling. Its fixed abscissae lift geometrically to halves of \(t\); rationality of the ordinate is required to create a reversed rational line. For \(E_6\) and \(t=(0,0)\), the transformation is \(x\mapsto-36/x\). This is an example of moving branch labels by symmetry while keeping the curve. Creating new compatible elliptic maps requires an actual change of the covering function field. [Branch changes and new elliptic factors](PULLBACK.md)

Replay with `python3 sockets.py` in this directory. The program reconstructs the weights from the historical height exponents, enumerates colored diagrams with a fixed elimination matching on a smaller complete universe, checks the orbit counts for all fifteen finite groups, and verifies the matrix products on the first five nontrivial chord cubes.

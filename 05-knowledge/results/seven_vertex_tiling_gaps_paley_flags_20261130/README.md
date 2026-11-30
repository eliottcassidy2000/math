# Seven vertices: fifteen cycle coordinates and the missing metagraph masses

2026-11-30. **PROVED**: path-gauge and equivariant module calculations, the endpoint involution, and the converse-merger support formula. **CITED**: the two inherited global exclusions and Luo Ming's Fibonacci classification. **FINITE-EXACT**: the size-seven total-mass histogram and Paley flag measurements at 3, 7, and 11.

## Three numbers with three different jobs

A fixed Hamiltonian path on seven vertices prescribes six arrows, not seven. The other fifteen are independent. Each is a chord of the spanning path and closes a unique fundamental cycle (of the underlying undirected graph), giving a cycle basis with lengths \(3,4,5,6,7\) and multiplicities \(5,4,3,2,1\). No orientation constraint is being imposed on those cycles. The presentations form a Boolean cube on these fifteen coordinates.

The four positive [triangular Fibonacci numbers, classified by Luo Ming](https://www.mathstat.dal.ca/FQ/Scanned/27-2/ming.pdf), are edge counts of \(K_2,K_3,K_7,K_{11}\). In the odd cases there is a stronger connection: the Paley tournament on \(p\) vertices has the affine group \(x\mapsto ax+b\), \(a\) a nonzero square, acting *regularly on directed edges*, since each directed edge determines a unique such map from \(0\to1\). This gives the numbers \(3,21,55\) as symmetry orders at \(p=3,7,11\); the replay checks that these are the full groups at those three orders, by enumerating permutations fixing 0 within its in- and out-neighborhoods. The unique two-vertex tournament has one arc and trivial automorphism group. Fibonacci membership selects these sizes, but is not a condition on the arc-regularity argument.

Thus \(21\) is simultaneously the number of arrows on the entire seven-site board and the number of ways to move a directed starting arrow around the Paley board. It is neither the number of free bits (15) nor the number of Paley presentations (9). The \(7\) and \(21\) exclusions are two different theorems: [THM-1370, ordinary paths](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) and [THM-4812, presentations modulo automorphisms](../../../01-canon/theorems/THM-4812-presentation-fibres-7-and-21-are-absent-at-every-order-orbit-product-lemma-vertex-transitive-lemma-closed-window.md). The latter uses a group-orbit reduction and finite certificates; neither exclusion is caused by \(\binom72=21\).

### The merged support is typed by parity

An automorphism fixing an ordered Hamiltonian path fixes every vertex, so the presentation count \(t=H/|\mathrm{Aut}|\) is the size of the set of free orbits on paths and is odd. For a converse-merged node let \(M\) be its total number of tilings:
\[
 M = t \quad\text{for a self-converse class},\qquad
 M = 2t \quad\text{for a distinct converse pair}.
\]
Thus all orders omit \(7,14,21,42\) and positive multiples of four as **total masses**. Conversely, a mass \(m\) odd can only come from an unpaired node of fibre \(m\), and mass \(2m\) from a paired node of fibre \(m\). The size-seven replay gives 456 classes on 32,768 tilings, 88 self-converse classes and 184 converse pairs (272 nodes). For example there are six unmerged fibres of size 19, but none is self-converse, so there are no nodes of mass 19 and exactly three of mass 38. This is a merger-only gap, not an obstruction to 19 Hamiltonian paths or to fibre 19. The mass histogram is reported in the receipt.

## A change of basis, not a loss of arrows

Work over \(\mathbb F_2\) on edge *differences* with an arbitrary reference orientation. Switching a set of vertices adds the cut of that set. Every switching class has a unique representative with prescribed orientations along any fixed spanning tree: choose a color for its root and propagate the required color differences along tree edges; the global color change has no effect. The chart of path tilings is therefore an affine copy of the switching quotient, dual to the ordinary binary cycle space. This uses the historical [tree gauges](../tournament_graph_trijections_20261020/TRIJECTIONS_AND_TREE_GAUGES.md); switching is not tournament isomorphism and does not preserve the Hamiltonian count.

Let \(W=\ker(\epsilon:\mathbb F_2^p\to\mathbb F_2)\) with \(\epsilon\) the coordinate sum. The binary edge space is \(\bigwedge^2\mathbb F_2^p\), via \(ij\mapsto e_i\wedge e_j\), with boundary contraction by \(\epsilon\). Choosing \(e\) with \(\epsilon(e)=1\) writes \(\bigwedge^2\mathbb F_2^p=\bigwedge^2 W\oplus(e\wedge W)\); contraction vanishes on the former and identifies the latter with \(W\). Hence the cycle kernel is canonically \(\bigwedge^2 W\), independent of which chart is picked.

For an odd prime \(p\), put \(m=(p-1)/2\). The translation group \(C_p\) acts on the edge basis with \(m\) regular orbits (the undirected difference classes); on the vertex basis there is one regular orbit. Since \(p\) is odd, the boundary exact sequence splits as \(C_p\)-modules, giving
\[
 H_1(K_p;\mathbb F_2)\cong \mathbf1^{\,m}\oplus W^{\,m-1}.
\]
At 7 the augmentation \(W\) splits into two complementary irreducible cubic modules, the two factors of \(\Phi_7\) over \(\mathbb F_2\) from the [Fano/Golay phase calculation](../frozen_flow_torus_knots_prime_codes_20261130/README.md). The fifteen bits thus decompose as \(3+2\cdot3+2\cdot3\). At 11 the augmentation is irreducible, since the binary Frobenius orbit has length ten, giving \(45=5+4\cdot10\). Under the whole odd affine square-multiplier group the invariant cycle space has dimension one, since it is contained in the invariants of a regular edge module and the all-edge vector has even degree. The invariant quotient of edge cochains likewise has dimension one: odd-order averaging makes invariant quotients exact, and the all-edge vector has nonzero triangle parity, so is not a cut. Only two switching classes in the path cube are fixed by the entire affine group, the ones represented by Paley and its converse. The translation-invariant chart has instead \(2^m\) points, which connects the 8 and 32 circulant choices to the path chart.

There are *two* unrelated-looking operations often called reversal. At fixed vertex labels, globally reversing every arrow adds the all-edge cochain. Refixing the path by switching alternate vertices leaves a toggle at precisely the even-length chords \(j-i\equiv0\bmod2\), not at every free tile. On an odd board these even-length chords number \(m^2\). The construction's tile complement toggles all \(m(2m-1)\) chords. The converse *on classes* can also be represented without switching by reversing the vertex order after reversing all arrows, inducing chord reflection \(ij\mapsto (p-1-j,p-1-i)\) on the tiling cube. At seven it fixes three coordinates and exchanges six pairs, so the fixed tilings number \(2^9=512\). In general the fixed-linear-space dimension is \(m^2\), equal to the even-chord count; at orders five and above, the even-chord coordinate subspace and the reflection-fixed subspace differ.

## Decode the Paley node by its starting and ending arrows

On the arc-regular Paley tournaments under discussion, every presentation has a unique normalized path starting \(0,1\). Keep only two of its end measurements, last step \(s=v_{p-1}-v_{p-2}\) and terminal vertex \(d=v_{p-1}\). The reflected presentation is obtained by reversing, negating, and renormalizing; its new vertex list is \((d-v_{p-1-i})/s\). Hence
\[
 (s,d)\longmapsto (s^{-1},d/s).
\]
The involution preserves whether \(d\to0\) closes the path because \(s\) is square. In the fixed sector \(s=1\) a path is blue (fixed by chord reflection) exactly if \(v_i+v_{p-1-i}=d\) for every \(i\). The number of blue paths with end \(d\) is therefore congruent modulo 2 to the population of the cell \((1,d)\); all other cells fall in pairs. This is a two-port refinement of the old [Paley7 flag counts](../chanpak_63_group_actions_20261129/GROUPS.md). The matching of reflected paths does not require global arc complement to be an automorphism.

| Tournament | Group order | Ordinary paths | Presentations | Blue | Closed |
|---|---:|---:|---:|---:|---:|
| Paley 3 | 3 | 3 | 1 | 1 | 1 |
| Paley 7 | 21 | 189 | 9 | 3 | 8 |
| Paley 11 | 55 | 95,095 | 1,729 | 37 | 1,101 |

At size seven the three blue terminal vertices are \(4,5,6\), all at last step 1. The unique open presentation ends at 4. The other seven-site circulant has \(175\) paths and seven automorphisms, giving the very different quotient 25 (see the inherited flag note). The numbers \(7\) and \(21\) genuinely occur as group orders on this board even though neither can occur as the size of a path fibre. Changing the quotient or forgetting which arrow is being normalized changes what the same integer measures.

### Replay

Run python3 replay.py or python3 -O replay.py. The program partitions the size-seven path chart by literal re-rooting on every Hamiltonian path, and redoes the Paley count by anchored DFS and ordinary subset DP. It checks the endpoint involution cellwise and the small group orders directly.

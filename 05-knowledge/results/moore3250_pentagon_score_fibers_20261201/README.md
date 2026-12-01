# The 3,250-site score fiber: branch transport, pentagon switches and fixed tilings

**2026-12-01.** Conditional on a degree-57 Moore graph \(G\); the Petersen and Hoffman–Singleton checks are unconditional. This connects the repo's [rooted matching search and 50-address partial lift](../moore_three_tournament_orders_20261130/README.md), [protected score-preserving closing bits](../hadwiger_pollock_closing_bits_20261129/README.md), [four-vertex marked contacts](../live_exterior_reader_20261116/ATOMS.md), [Moore odd-cycle packings](../moore_chanpak_pentagon_packing_20261128/README.md), and [arc-response Hessian](../moore_tournament_arc_response_20261201/README.md). It concerns orientations and tournaments **over a Moore support**, not a completion of the support.

## 1. The rooted matching board is a pentagon coordinate system

Let \(d\) be the degree and \(n=d^2+1\). A radius-two tree at root \(r\) has \(d\) branch heads and \(d-1\) leaves per head. All off-tree edges are single contacts in the perfect matchings between branch pairs. Such a contact \(uv\) closes a pentagon \(r,h_i,u,v,h_j,r\). Consequently:

* The fundamental pentagons are an **integral** basis for circulation on \(G\). In any fixed signing of the arcs, a circulation is determined by its coefficients on the off-tree edges: subtract the corresponding signed fundamental cycles and the remaining flow, supported on a tree, must vanish by stripping leaves.
* Their number is \(\binom d2(d-1)=|E|-n+1\), giving 1, 6, 126 and 89,376 in degrees \(2,3,7,57\). In degree 57 the 89,376 directions are grouped into 1,596 sets of 56, precisely the branch matching tables. Algebraic independence does not mean simultaneous legal reversal: many fundamental cycles share the same two first-layer arcs.
* Pair 56 branch heads, and choose one actual matching contact for each of the 28 disjoint pairs. This gives 28 edge-disjoint pentagons through the same root, with no other vertex shared. It is the most possible through a given root, as each consumes two root arcs.

This is the flow part of the previous tournament Hessian: a collection of arc reversals preserves each labeled score iff its signed flow is a circulation. When the support has girth five, no directed triangle or square confined to it does that job. The shortest generators are pentagons, rather than the triangle/square switches available on unrestricted tournament edges.

**Exact leaf and branch guards.** Direct only the off-tree contacts and put \(\rho(v)=\deg^+_{\rm off}(v)-\deg^-_{\rm off}(v)\) at a leaf. Prescribe full imbalances \(\sigma(v)=\pm1\), summing to zero. Then a leaf-to-head edge, signed positively toward the head, must be \(\sigma(v)-\rho(v)\). For a whole branch \(S_i=\{h_i\}\cup V_i\), the head-to-root edge, signed positively toward the root, must be
\[
 \sigma(S_i)-\sum_{v\in V_i}\rho(v).
\]
All these signs must be \(+1\) or \(-1\). If they are, they give the unique completion: the leaf equations are immediate, subtract them from the branch sums to get the head equations, and the root equation follows by zero total. This is an orientation-level analogue of the repo's individual-row and whole-branch tests; it cannot replace the adjacency transport tests.

## 2. Orient any chosen half high, even with local flips reserved

For the degree-57 support, the Laplacian gap \(50\) gives \(|\delta_G(S)|\ge 50s(n-s)/n\ge25s\), where \(s=\min(|S|,|V\setminus S|)\). Indeed use the Rayleigh quotient of the centered indicator vector.

Given some preoriented edges \(F\), write \(\beta_F\) for their out-minus-in vector and \(R=G-F\). The necessary and sufficient condition for the remaining orientation, with imbalances \(\sigma\), is
\[
 \big|\sigma(S)-\beta_F(S)\big|\le |\delta_R(S)|\quad\hbox{for every }S.
\]
For sufficiency the desired outdegree \(b_v=(\deg_R(v)+\sigma(v)-\beta_F(v))/2\) is integral by parity, and the singleton inequalities place it between zero and \(\deg_R(v)\). The cut condition says \(\sum_{v\in S}b_v\ge |E_R(S)|\), with equality at the whole vertex set. Match each edge to its tail in a bipartite assignment with \(b_v\) tail slots at \(v\): for any group of edge-nodes whose endpoints lie in \(S\), its size is at most \(|E_R(S)|\). This proves Hall's condition and gives a constructive form of [Hakimi's orientation criterion](https://doi.org/10.1016/0016-0032(65)90340-6).

Since \(|\sigma(S)|\le s\), it follows that **any** split of the 3,250 labels into 1,625 high and 1,625 low admits each of the following:

1. Arbitrary prescribed edge directions subject to a maximum of **12 prescribed incident edges** at any vertex. Indeed \(|\beta_F(S)|\le|\delta_F(S)|\le12s\), so the sufficient budget is \(s+24s\le|\delta_G(S)|\).
2. A preoriented union of balanced circulations of maximum prescribed degree **24**, since now \(\beta_F=0\) and only \(s+24s\) is needed. Each edge-disjoint directed cycle can later be reversed independently. In particular every individual fundamental pentagon can be directed and then reversed inside *any* prescribed high/low fiber. Its difference vector is the corresponding integral basis vector up to a sign. The affine span of each fiber of marked orientations has dimension **89,376**, and differences of Boolean orientations generate the entire circulation lattice.
3. The 28 root petals in §1, despite degree 56 in the prescribed subgraph at the root. For a smaller cut side \(S\) not containing the root, at most \(2s\) used edges cross. If it contains the root, at most \(56+2(s-1)\) cross, and \(25s-(56+2(s-1))\ge s\) for \(s\ge3\). For \(s=1,2\) the simple graph bound \(57s-s(s-1)\) on the original cut gives the residual budget at least \(s\) directly. All petals can be directed in advance in any chosen sense.

Thus no contradiction can follow from the **orientability** of sparse local contacts alone, once an actual Moore support is assumed. The hard constraints still concern placing the correct contacts, or controlling an observable not determined by scores.

## 3. A common tiling with at least 1,098 independent pentagon switches

Every nonbacktracking three-edge path of \(G\) has nonadjacent endpoints (girth five), and their unique common neighbor closes a simple pentagon. There are \(nd(d-1)^2/10\) pentagons in total, \(d(d-1)^2/2\) through each vertex and \((d-1)^2\) through each edge. For the last count, extend an edge at both ends to an ordered three-edge path with the edge central and choose its direction once. On a pentagon this gives one such path per fixed central edge direction and hence no overcount. The vertex count follows because each pentagon incident to a vertex uses two of its incident edges.

Take an inclusion-maximal family of edge-disjoint pentagons in which no vertex belongs to more than 12 selected cycles. If its size is \(t\), every pentagon either shares a used edge or hits a saturated vertex. There are \(5t\) used edges and at most \(5t/12\) saturated vertices. Counting their incident pentagons with possible overcount yields
\[
 \frac{nd(d-1)^2}{10}\le
 5t(d-1)^2+\frac{5t}{12}\frac{d(d-1)^2}{2}.
\]
At \(d=57\) this proves \(t\ge1098\), out of 58,094,400 pentagons. Choose directions along those cycles and apply §2. A labeled cube of \(2^{1098}\) distinct marked orientations results. Unlike the full 89,376-dimensional affine hull, these particular generators really can be reversed in every combination.

The cube can live in **one and the same Hamiltonian-spine tiling chart**. On the complement of \(G\), minimum degree \(3192\) is above \(n/2\), so [Dirac's theorem](https://doi.org/10.1112/plms/s3-2.1.69) gives an undirected spanning path using no marked arc. Direct it in order. The Moore local-board partition assigns each such prescribed arc to a unique common-neighbor board. Inside each 57-vertex board these prescriptions form disjoint directed subpaths of the chosen spine. Concatenate them into a linear order of the local vertices, then use a regular cyclic tournament in that order; it respects every prescription. This keeps all local boards regular while leaving every marked arc free. Each global tournament has the same physical spine, the same labeled near-regular score vector, and the same extremal number of cyclic triangles. The claim concerns distinctly labeled tilings, not necessarily distinct unmarked isomorphism classes or counts.

For this decorated object neither the neighborhood boards nor the branches are Gallai modules. In fact a nontrivial common module would have to be a module of the undirected support: every outside vertex sees all or none. If it contains an edge, an outside neighbor produces a triangle, whereas no outside neighbor violates connectivity. If it is independent, any two of its vertices have the same \(d\) external neighbors, forcing a square. Thus the marked object has no nontrivial such module. The rooted chart is an organization of contacts, not a lexicographic product decomposition.

## 4. Small-model replay and the path-count distinction

Every fixed-score orientation fiber of any graph is connected by directed cycle reversals: the arcs on which two orientations differ form a balanced directed subgraph in the first orientation, and so decompose into directed cycles. Reversing each cycle gives the second. An integral fundamental basis alone would not prove that its constituent pentagons are *legal* moves at every intermediate state. In the Petersen graph, exhaustive enumeration of all \(2^{15}\) edge directions establishes that each of the 252 balanced labeled score fibers is connected using directed pentagons alone. That is an exact small model, not a degree-57 connectivity theorem.

The Petersen check also gives a new literal **same-score \(+2\)**. Keep the nonedges in their original tournament orientations and reverse only the directed pentagon \((1,6,2,4,9)\) (zero-indexed lexicographic two-subsets). The two tournament out-neighbor masks are:
```
654,124,944,372,609,449,901,282,531,170
654,572,992,372,101,449,899,282,531,184
```
The labeled scores remain \((5,5,5,5,4,4,5,4,4,4)\). The Hamiltonian counts are \(15393\to15395\) by subset DP, with midpoint \(15394\equiv1\bmod3\). In the previous Hessian session the entire 15-edge Petersen set gave a \(+2\), but exchanged the high and low labels. This five-edge move preserves them pointwise. It is the literal bridge from the earlier closing-bit and joint-flip studies to the rooted Moore basis. It does not assert that each of the 1,098 degree-57 switches gives an independent Hamiltonian bit, or that any prescribed absolute odd target is achieved.

Run `node replay.js` for the pentagon geometry on the three known supports, all 252 Petersen fibers, the explicit count pair, and the degree-57 numerical bounds.

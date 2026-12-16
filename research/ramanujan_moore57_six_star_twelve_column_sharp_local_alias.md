# Twelve columns are sharp for local six-star parity rigidity

The [eleven-column upper bound](https://github.com/eliottcassidy2000/math/blob/ebfb28488b49dcd0d003ed3fca23da4f1dddc6db/research/ramanujan_moore57_feasible_switch_aliases_need_five.md) for a singular six-star shore is sharp under the local block, support-cycle, degree-preservation, triangle and four-cycle constraints. Here is an explicit 6×12 change with zero pooled parity but 96 nonzero integer pooled entries. This is **not** a full degree-57 graph or a claim that the global packet design can be completed.

## Latin-square construction

Partition the six left packets into owner pairs (0,1), (2,3), (4,5). Their positive anchor blocks are the six stars on the 15 edges of K₆. Use three groups of four right packets, labelled (g,j), g=0,1,2 and j in Z/4. For each (a,b) in (Z/4)² use one negative Latin anchor in precisely these three packets:
```
(0,a), (1,b), (2,a+b).
```
There are 16 Latin anchors and they give four anchors to every right block. The fifth anchor of each block is shared with the packet labelled j+2 in its group, giving six additional anchors. Different blocks meet at most once. Inside a group, the only intersecting pairs have one index in {0,1} and one in {2,3}.

In the first graph attach right packet (g,j) to owner 2g+[j≥2]; in the new graph attach it to the other owner in that pair. Every right packet has one edge to the left bank in both graphs, and every left packet has two right contacts. The two packets at any left owner in either graph are disjoint blocks. Every right packet has just one left owner, so a conflicting second common neighbor on the six-star side is impossible. These checks concern the shown induced scaffold, not the required absolute cross degrees in the full equality layout.

At a Latin anchor the three transfers are a perfect matching of the six owners. The signed coverage change therefore has three +1 and three −1 entries. Every left pair anchor reads the sum of its endpoints, so the integer pooled change has three +2 and three −2 entries per Latin anchor. At any of the six additional anchors two opposite transfers cancel integrally. The full pooled array has 48 entries +2, 48 entries −2, and no others nonzero.

## Explicit support-cycle embedding

Each sign can have a 45-cycle. Number the left 15 pair anchors by lexicographic order of the pairs i<j. Their positions on the positive cycle (indices 0–44, zeros allowed) are
```
[17,6,21,12,0,22,11,1,5,2,16,10,7,15,20].
```
The marking places the three edges of each round-robin matching consecutively, with a gap of two empty positions between rounds. Number the Latin anchors by 4a+b, then number the six extra anchors by 16+2g+(j mod 2). Their positions on the negative cycle are
```
[0,12,8,4,6,2,14,10,16,28,24,20,22,18,30,26,32,34,36,38,40,42].
```
Within every packet no two marked support anchors are at cycle distance one or two. On each side the anchor-block overlaps are at most one, so the support cycles plus the attached named blocks have no triangles or squares. Adding the displayed cross edges creates none: any potential cross square through a support anchor would need a repeated anchor among the opposite neighbors of one packet, and the cross graph itself has degree one on the right. Directly checking common neighbors for every pair of the 108 displayed vertices gives zero triangles and zero four-cycles for both choices.

The older [named cyclic voltage archive](https://github.com/eliottcassidy2000/math/blob/215959828ed9d954244bd4605cf939e975c7b000/05-knowledge/results/lovasz_binary_cyclic_voltage_hamilton_transfers_20261210.md) uses a marked lift to retain information a cyclic quotient forgets. The concrete analogue here is explicit: the Latin anchors sample all three owner transpositions, while the six private pair anchors cancel as signed differences. The next test is whether the missing packet contacts and the signed absolute degree law permit the scaffold inside an actual equality layout.

## Reading back the unknown bundle orientations

Let each of the three bundles independently choose its old or new wiring, giving eight states. Assume the marked scaffold and outside contribution to a chosen pooled count are supplied. At a Latin anchor, a left pair anchor between two different bundles sees the sum of two chosen literals of their two orientation bits. Its carry (the second least significant bit of the residual count) is one exactly on the chosen assignment of that bit pair. Any of the four assignments of any pair is available by choosing the two owner endpoints. A left pair within one bundle yields constant residual count one, and an additional anchor yields a constant carry. Thus the nonconstant carry queries are exactly the twelve two-bit assignment tests.

**Four adaptive reads are optimal.** The first informative query splits the eight states 2 versus 6; two further binary answers cannot resolve the six-state branch. Conversely determine two bits with at most three assignment queries, then fix a satisfied literal of one of them to query the last bit.

**Five nonadaptive reads are optimal.** Regard each permitted test as marking one edge of the cube of eight states: the two endpoints differ in the one unfixed bit. For the read signatures to separate vertices, the marked subgraph can have at most one isolated vertex, and no component consisting of one edge (its endpoints would have the same signature). Four marked edges therefore cover at most six vertices: there can be at most two nontrivial components and each has at most one more vertex than edge. For a five-read construction take three assignments of the first two bits and two queries of the form “first bit equals a and third bit equals 0”, one for each a.

The full flip of all three orientations also changes exactly 16 directional coverage labels at each of the six left packets (the 16 Latin anchors) and eight at each of the twelve right packets (the symmetric difference of its two owner stars). In a full Moore comparison each changed directional label forces at least one changed grid-to-packet contact, and the displayed 96 integer pooled entries of magnitude two force at least 96 grid-to-grid edge changes because each edge contributes to at most two entries. Thus a realization of this full flip would need **at least 288 grid-related edge changes**. The local query optimum is not a claim of such a realization.

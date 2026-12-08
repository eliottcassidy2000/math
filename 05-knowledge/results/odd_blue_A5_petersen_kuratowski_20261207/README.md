# Odd blue parity: the seven-site K₃,₃ and the five-label Petersen dictionary

The relevant older routes are the [Petersen/Heawood/Paley comparison](../procgen_petersen_20261001_petersen_heawood_paley.md), the [finite unit-distance Petersen construction](https://github.com/eliottcassidy2000/math/commit/b75f4939293794c04521a88a0dd4b620621f034a), the [Paley double Fano design](../collatz_mod6_20260922_paley_fano_octonion_design.md), and the [frame-sensitive triangle change law](../metagraph_window_memory_and_hidden_lines_20261207/README.md). Here bipartite refers to the blue line support on ordinary isomorphism classes. Every blue endpoint is self-converse, so merging converses makes no further identifications on that support.

## 1. Why the odd blue graph is bipartite

Take a frame t with Hamilton spine from s to e, and F(t) formed by complementing the nonspine arcs. As in the previous packet,
    c3(F(t))−c3(t)=d_t(s)−d_t(e)−1.
This follows by comparing the degree vector to its full complement and then putting back the spine. A blue frame is fixed by reflection followed by converse, hence d_t(s)+d_t(e)=n−1. Its triangle jump is consequently
    2d_t(s)−n.
For odd n this is odd, so c3 parity is a global two-coloring of the blue support. There are no blue loops or odd blue circuits at odd n. No claim follows about all black edges. At even n the jump is even and the same argument does not produce bipartiteness. In the odd case, composing **two** blue edges stays on one shore; the resulting projection need not be bipartite.

## 2. Exact first nonplanarity, and the price of restoring the ports

A direct enumeration over blue frames alone yields:

| n | Blue literal lines | Distinct blue class pairs | Ordinary nodes incident | 4-cycles in simple support | K₃,₃ copies |
|---:|---:|---:|---:|---:|---:|
| 3 | 1 | 1 | 2 | 0 | 0 |
| 5 | 8 | 8 | 8 | 1 | 0 |
| 7 | 256 | 246 | 88 | 372 | 4 |

At five the four degree-three vertices form the unique square, and each has one pendant edge. Thus the five-site blue graph is planar. At seven a K₃,₃ is **literal**, so seven is the first odd order with nonplanar blue support. For a transparent certificate, use the following 3×3 table of seven-vertex end masks; bit j in row i marks i→j. Each entry is one blue framed end, and complementing every nonconsecutive arc produces its opposite end.

~~~text
42,68,9,82,39,78,21   | 42,108,9,112,39,68,21 | 6,52,40,19,101,73,15
22,20,120,19,96,75,11 | 50,68,89,19,34,78,25  | 34,108,25,49,35,68,29
118,68,72,19,102,78,8 | 118,108,72,49,102,68,8| 102,68,8,19,103,78,12
~~~

Canonicalize ordinary tournament labels separately on both ends. The displayed ends are constant by row in class and the partners are constant by column, with three distinct row classes and three distinct column classes. The [replay](replay.js) recomputes this from the definition and counts each K₃,₃ by choosing three even-shore nodes and three common odd neighbors. It also finds maximum distinct blue degree nine. Thus walking two steps and forgetting the common intermediate node makes a K₉ in one shore: any pair of these nine neighbors is joined by a two-step walk through that node. In particular K₅ is physically present as a projected clique, not as a literal odd-order blue subgraph. The star underlying this projected clique is itself planar.

**Marking changes the answer again.** Refine the nodes on just one shore by preserving the ordered initial/terminal vertices of the framed path, up to an isomorphism of the underlying tournament preserving those marks. None of the four ordinary seven-site K₃,₃ copies has a lift with all six underlying classes still distinct under this refinement, for either choice of shore. This is finite-exact; the replay tests the marked version directly. It bars the naive method “pad three identical port pairs on each row” for these examples. It does not bar all subdivisions, other orders, or other extensions that move the ports.

## 3. What A₅, Petersen and K₅ really share

Start with any five distinct blue neighbors of one node in the order-seven example. Label them 1,…,5. Their two-step support has a K₅. The ten unordered pairs of these marked directions are its edge set. Two are disjoint exactly when they are adjacent in the Petersen graph KG(5,2). Thus K₅ and Petersen can be read from the **same physical five-direction packet**, but at different stages: K₅ from pairwise two-step reachability, Petersen from disjointness of those pairs. This is not a claim that Petersen is a subgraph of the odd-order blue metagraph, which it cannot be.

The parity-respecting lift of this Petersen construction is the incidence graph between the ten 2-subsets and ten 3-subsets of the five labels, with an edge for inclusion. Complementing the 3-set identifies it with the opposite copy of a 2-set, and inclusion becomes disjointness: this is the bipartite double cover of Petersen (the Desargues graph). A₅ acts on both shores by label permutations and preserves incidence. It is transitive on the inclusion edges: the stabilizer of an inclusion has order |A₅∩(S₂×S₁×S₂)|=2, giving all 30 edges. Complementation, not an even permutation, gives the deck involution swapping shores. More generally a genuine A₅ action on a connected bipartite graph must preserve its two shores, because a shore swap would define a nontrivial homomorphism A₅→C₂, impossible as A₅ is generated by 3-cycles. No claim is made that A₅ acts on an unmarked tournament: tournament automorphisms have odd order, and arbitrary relabelling acts trivially on isomorphism classes.

The 2/3 incidence graph has no 4-cycle: two distinct 2-sets are contained in at most one common 3-set. It is nevertheless nonplanar. It is connected, cubic, edge-transitive, and contains a 6-cycle, hence has no bridges. Its girth is six and Euler's formula would require 12 faces on 20 vertices and 30 edges, while the face length bound allows only 10. By [Kuratowski's theorem](https://kostochk.web.illinois.edu/math582/kuratowski.pdf) it contains a subdivision of K₃,₃ (degree three rules out a subdivision of K₅), although it has neither as a literal subgraph. Conversely the point-edge incidence graph of K₅ is bipartite as well, but stays nonplanar because it just subdivides each K₅ edge. Thus triangle parity excludes literal odd-cycle obstructions, not nonplanarity. The metagraph shows both readings in one place: a literal K₃,₃ across shores, and a K₅ created by projecting onto just one shore.

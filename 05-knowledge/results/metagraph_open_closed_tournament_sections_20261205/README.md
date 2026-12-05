# A tournament on the four five-site classes of sizes 9,9,13,11

This continues the [Paley to golden closure](../twin_gap_five_slot_paley_golden_closure_20261205/README.md) and the [five-site colored lifts](../five_site_fermat_lifts_20261203/README.md). Use the marked ascending Hamiltonian spine and the standard axis flip τ and bit complement φ on its free chords. Blue means τ-fixed presentations, black means the other presentations. An ordinary arc reversal is a different operation from φ.

## A canonical direction on the physical complement lines

Call a tiling *open* when its endpoint chord goes from the first vertex to the last, and *closed* when it goes back, completing the marked path to a cycle. The complement flips this chord. So direct every physical complement line **open to closed**, then take the isomorphism class at each end. In general the result is a directed multigraph; a pair of distinct classes gives one unambiguous tournament edge if it has at least one line, all in the same direction. Do not break ties by numbering classes. The reflection τ preserves the closing bit, so this orientation is compatible with the metagraph's axis symmetry.

For n=5 use forward=1 on the lexicographic free chords (02,03,04,13,14,24). Label the classes by representative masks A=0, B=1, C=2, D=4. Their tiling counts are (9,9,13,11), all with trivial automorphism group. Their open counts are (4,4,3,6), and blue endpoint counts (3,1,3,3). The two 9s have the same scores and open counts; their blue counts distinguish them.

| Directed edge | Type | Open masks | Corresponding closed masks |
|---|---|---|---|
| B→A | two black | 5,36 | 58,27 |
| A→D | one blue | 30 | 33 |
| D→B | one blue | 4 | 59 |
| A→C | one blue | 37 | 26 |
| B→C | two black | 21,38 | 42,25 |
| D→C | two black | 13,44 | 50,19 |

Thus the two nines and the eleven form a directed triangle; thirteen is a sink. The blue graph of these four nodes is the path B–D–A–C, and the black support is its complementary path. There are 42 tilings across the four nodes: 18 endpoints of inter-node lines inside the four, eight endpoints of four loops, and 16 external endpoints. In particular B,C have two black comparisons and **no ordinary one-arc reversal between them**, verified independently by testing every arc on the B presentations. So the three-plus-one object is not an ordinary flip clique.

One can add either one of the converse padding classes (minimum masks 7 and 52, each with five tilings), not both. Each is a universal source to this quartet. These are the two maximum size-five consistent-orientation cliques at n=5.

## What survives at other sizes?

For the exact open-to-closed complement test:

| n | Number of isomorphism classes | Witness clique size | Status | Example minimum class masks |
|---:|---:|---:|---|---|
| 3 | 2 | 2 | maximum | 0,1 |
| 4 | 4 | 2 | maximum | 0,3 |
| 5 | 12 | 5 | maximum | 0,1,2,4,7 |
| 6 | 56 | 5 | maximum | 15,3,35,10,26 |
| 7 | 456 | 9 | maximum | 408,472,824,216,412,396,188,88,248 |
| 8 | 6880 | 7 | lower bound only | 8992,9596,11937,10146,1852,7772,7937 |

At n=4 the loop-free complement support is just a star K_(1,3); imposing no direction still does not get a clique of size n−1. So there cannot be an every-n theorem with literal complement lines. The claim for n≥5 has been tested positively through n=8, not proved. As a targeted negative check, append a ninth vertex to each of the seven displayed n=8 minimum-mask presentations, fixing the last arc of the spine and ranging over all 128 other comparison rows. This gives 865 distinct order-nine classes and 1,722,799 marked presentations, but the largest consistent clique among *just these classes* has size four. This is not an n=9 counterexample: the inherited presentations and append-only placements are restricted.

Replay: list masks in integer order. On an unassigned mask enumerate that board's directed Hamiltonian paths by DFS. For each path, read the free-chord orientations in path order and mark its mask with the current class identifier. This fills exactly the isomorphism class: every spine presentation is obtained from some directed Hamiltonian path. Then, for each open mask t, add class(t)→class(φ(t)). Ignore loops; retain unordered pairs occurring in exactly one direction. Branch on the first remaining vertex and recurse on its neighbors in the remaining list (discard branches whose size plus remaining candidates is below the best). For n=8 stop after obtaining the seven-node witness. For the n=9 restricted test first build the set of classes from the append candidates, then enumerate the whole path fibers of just those representatives before building edges.

The count identity behind the orientation is exact. If H(T) and K(T) count Hamiltonian paths and Hamiltonian cycles (cycles up to rotation), and g=|Aut T|, then
    closed = nK(T)/g,  open = (H(T)−nK(T))/g.
A directed cycle opens in n places. The automorphism action on paths is free, so both counts divide by g. These give lower bounds on available indegree/outdegree endpoints for any proposed tournament inside the class quotient (in particular incoming degree cannot exceed closed count). Any non-strong class has no closed port, so any consistently oriented clique can contain at most one such class. The two possible sources extending the displayed quartet are precisely the two non-strong singleton paddings of the strong four-site class.

## A genuine n−1 section for abstract two-flip comparisons

Start with the ascending transitive n-tournament. For each g=1,…,n−1 reverse 0→g. At g=1 the board is isomorphic to the transitive class. For g≥2 the interval [0,g] is the unique nontrivial strongly connected component and has size g+1, so these are n−1 distinct classes. More generally allowing the lower endpoint i to vary gives 1+(n−1)(n−2)/2 classes, distinguished by component size and the number i of earlier singleton components.

For g≥2 the path count is 1+2^(g−1): the increasing path does not use the reversed arc, and every path using it puts an arbitrary subset of the internal g−1 vertices before traversing g→0, the rest after, in increasing order on both sides. For every distinct pair of chosen classes there is a two-flip comparison on the same labeled vertex set: undo the old backward arc and insert the new one. Direct the comparison by the strict net path gain. This gives a transitive tournament on n−1 class nodes at every n≥2, with actual two-flip witnesses, but not necessarily a monotone intermediate path. It is not a complement-clique proof: before the full-span class the listed boards are nonstrong and cannot link to each other via open-to-closed complement lines.

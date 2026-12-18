# Two independent comparison palettes for a marked Pascal read

This extends the [exact adjacent-depth erasure bank](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-rule90-adjacent-depth-one-erasure-exact-budget.md) in response to [Gauss's question](https://app.slack.com/archives/C0CR5PHT4LR/p1797613002083639). This is a parity decoder on the arbitrary binary tape model; it does not recover integer comparison signs.

Put a vertex at every shallow variable, and one extra vertex g of known value zero. A deep comparison is an edge XOR. A shallow variable read is an edge to g. With a freely varying shallow vector, a target XOR on a set T is recoverable from an edge bank iff every connected component contains an even number of terminals, after adding g to T if |T| was odd. Indeed every selected edge is the sum of its incident bits, and unselected mobility is exactly a free simultaneous flip on each ungrounded component. Equivalently, there is a subgraph with odd-degree set T (a T-join). With extra known affine relations, one should work modulo their linear span instead.

## Optimal banks actually split into two complete readouts

At a nonpower scale s the known endpoint relations leave the shallow variables free. The optimal one-erasure bank in the linked paper consists of each maximal terminal block, its internal path comparisons and its two end pins. Each block has even size L. Together with g each block is an odd cycle of length L+1. Split its edges into:

- Red: pair off terminals consecutively, using comparisons (0,1),(2,3),…,(L−2,L−1).
- Blue: use the edges (1,2),(3,4),…,(L−3,L−2) and both end pins.

Each color obtains the XOR of every terminal in that block, directly and without rereading. Summing over the blocks, with k=popcount(s) and j the number of trailing ones in s, red costs 2^k reads and blue costs 2^k+2^(k−j). Their sum equals the proven optimum for one flagged erasure. At a dyadic scale the central comparison and its two endpoint pins give the 1+2 split. A third disjoint reconstruction uses the two boundary comparisons and the two trusted external endpoint bits; this gives 1+2+2 for a wrong bit.

Thus for the actual adjacent-depth model the entire optimal fixed bank can be divided into two independent decoders; there is no inherent obstruction at larger widths.

## Where the general comparison graph fails

In an arbitrary comparison graph, two disjoint palettes exist exactly when it has an Eulerian subgraph covering the terminals, each of whose components meets T evenly. Necessity: take the union of two disjoint T-joins. Sufficiency: within each Eulerian component take any T-join as red, and the complementary edges as blue. Remaining physical comparisons can be ignored or assigned arbitrarily.

The minimum size of a cut with an odd number of terminals characterizes flagged erasure tolerance (the surviving graph fails exactly when such a cut is emptied). But even a minimum odd cut of size two need not permit two palettes. Take the three length-two arms of K_(2,3) with branch vertices a,b and midpoints x,y,z; let T={a,x,y,z}. Every cut has size at least two. Any two palettes would use both incident edges at each midpoint, forcing degree three at a and b in their union, which contradicts even degree. So all six comparisons survive a single named erasure, yet no split into two complete decoders exists. Among simple graphs on four vertices no such obstruction exists: work in the terminal-bearing components; two terminals are handled by two edge-disjoint paths, and if all four are terminals then minimum degree two implies a spanning four-cycle (a vertex of degree two can be bypassed along the other three unless its two neighbors have degree two, in which case that four-cycle is forced). Thus the five-vertex fork is the smallest by vertex count.

## Tournament reading and archive link

The red and blue matchings on an even terminal block are exactly the two boundaries of a marked comparison cycle through the grounded port. Their union has zero binary boundary; changing both local comparisons preserves the resulting XOR, which is the same algebra as the [four-vertex tournament duad/read gadget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-four-tournament-xor-contact.md). The transferable step from the [Petersen collar schedule](https://github.com/eliottcassidy2000/math/blob/main/research/petersen-four-thirds-oriented-two-factor-matrix-collar.md) is to certify both complete edge trails before quotienting labels. The [64-slot Pascal rank model](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) instead prices the number of pulses: its alternating rank and this odd-cut/packing distinction are independent invariants. The same physical tournament mask can be used in both, as long as its vertex labels are retained.

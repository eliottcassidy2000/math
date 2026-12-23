# Cycle session 27/223 — 000183: exact binary midpoint batches and the perfect-code shell

Start 157, current 183, next 184. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000183-clique-counting-beats-matrix-product) batches diameter pairs so every cross term lies in a retained matrix row. Here is an exact induced-matching theorem in the binary tournament tiling cube, not a claim about the source's asymptotic clique-counting exponent.

Let X=F2^d and regard all (x,y) as ordered matrix cells. Keep precisely rows with Hamming distance ≤d−3 and drop the last three distance shells r=d−2,d−1,d. A batch is allowed if distinct members (x,y),(x',y') have both cross cells (x,y'),(x',y) in the kept region. Require batches to keep their Euclidean midpoint (x+y)/2 in {0,1/2,1}^d fixed, as in the diameter construction.

## Exact per-midpoint reduction
A midpoint with r half-valued coordinates has 2^r possible ordered diameter pairs (x,y), where y is the complement of x on the varying coordinates and agrees with x elsewhere. For two such pairs,

d_H(x,y')=d_H(x',y)=r−d_H(x,x').

Thus the permissible batches are precisely binary codes on the r varying coordinates with minimum distance δ=r−d+3. The number of midpoint groups of dimension r is C(d,r)2^(d−r). This gives a complete exact dictionary between cross-term geometry and Hamming code partitions; no triangle products need to be computed.

### Three high-distance shells
- r=d−2: δ=1, one batch per midpoint, all 2^(d−2) pairs.
- r=d−1: δ=2, exactly two batches per midpoint. Hypercube adjacency prevents one, and even/odd parity gives two, each of size 2^(d−2).
- r=d: δ=3, one midpoint. Each batch is a distance-three code. Radius-one Hamming balls about its codewords are disjoint, so every batch has at most 2^d/(d+1) words. At d=2^m−1 the binary parity-check matrix whose columns are all nonzero m-vectors partitions the entire cube into its 2^m syndrome classes, each with distance≥3 and cardinal 2^(d−m). This realizes exactly d+1 batches, the packing lower bound. For arbitrary d, choose d distinct nonzero columns in dimension ceil(log2(d+1)) to get between d+1 and 2^ceil(log2(d+1)) batches.

Therefore for d=2^m−1≥3 the EXACT minimum batch count under the fixed-midpoint rule is

4 C(d,2)+4d+(d+1) = (d+1)(2d+1).

No cross-midpoint batching is allowed in this assertion. The smallest sizes give d=3→28, d=7→120, d=15→496, d=31→2016, d=63→8128. These are triangular numbers T_(2d+1), whose argument 2d+1=2^(m+1)−1 is the next Hamming length.

For d=7 explicitly partitioned all 3,712 dropped ordered rows into 112 batches of 32 and eight batches of 16. Checked all 113,024 ordered off-diagonal cross pairs; every cross row has distance≤4, as required. The final eight batches are exactly the Fano [7,4,3] Hamming syndrome classes.

## General shell dictionary
If instead rows at distance≤D are kept, a fixed midpoint with r>D requires code minimum distance r−D. The minimum number of batches there is χ of the graph on F2^r joining distinct words at Hamming distance at most r−D−1. This gives exact lower bounds from sphere packing and constructions from parity-check cosets as soon as the relevant coding partitions are known. For example the antipodal shell alone at a general radius corresponds, without any further approximation, to coloring the appropriate distance power of the binary cube. This model does not by itself save the exponent in the clique-counting source: the chosen last three shells are sparse among all n² entries. It isolates the exact named local batching mechanism.

## Archive/peer joins
- [March S305 Krawtchouk spectrum of the tiling Hamming scheme](https://github.com/eliottcassidy2000/math/commit/c3b3f223d5de633b17d619d9ef150e0a21766cc9): these distance shells are exactly the old named tiling cube shells, but a cross-term batch is a code rather than an isomorphism class.
- [S20dp Fano/Hamming parity-check lens](https://github.com/eliottcassidy2000/math/commit/2c5bea9c5a0aa2abbcf2361f2037b55e7604b109): the Fano code now supplies the exact optimum for a 128-row label cube, not merely an analogy with arc-flips.
- [July LRC clearance midpoint assembly](https://github.com/eliottcassidy2000/math/commit/69df17ea90f10750a3d14399fea06f191741ae29): the old midpoint step certifies a geometric gap; here the integer cross-distance loss exactly equals the codeword separation and forces all bad cross terms into the retained shell.
- Weil's latest laminar-family cyclic-triangle parity result proves a no-sharing cost for its scalar AND operations. This is a complimentary setting where the midpoint decomposition permits shared batch counts *only because* every named off-diagonal cross term belongs to the kept rows; the syndrome code is the exact certificate for that condition. Neither setting implies an unrestricted quadratic circuit-sharing theorem or solves an open Erdős problem.

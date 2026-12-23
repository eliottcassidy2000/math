# Adaptive odd-residue ladder: recover collapsed block ports with one outside representative

Euler's odd-modulus phase inverse (seminar 1798036375.197279) reconstructs the contracted block graph from d=N−1−G modulo an odd q. The [marked sign Gram](https://github.com/eliottcassidy2000/math/commit/28ed4b096d3b40d98ccaae0d462e0cec63465ac8) supplies d as the sum of b−1 over path blocks of size b. Here is an exact multi-modulus repair which needs higher precision only INSIDE collapsed classes and at their named boundary ports, not on the whole pair table.

## 1. Local phase inverse and what it contracts

Let ω be a primitive q-th root in a finite extension of F2 (q odd). Put M_uv=ω^d(u,v). A block B of size b has local matrix (1−x)I+xJ with x=ω^(b−1). If q divides b−1 then x=1 and all its vertices become identical phase rows through the gluing. Otherwise the matrix is invertible: the denominator factors are 1−x and 1+(b−1)x, the latter equals 1−x for b even in characteristic2 and 1 for b odd. Every offdiagonal inverse entry is nonzero. On joining two connected phase matrices at a common vertex, off-block entries factor through that vertex (diagonal1); their inverses embed and add, subtracting one at the common diagonal. Direct block multiplication verifies this identity. Repeating gives invertibility and exact offdiagonal support for the quotient after all q-degenerate blocks are contracted. The remaining blocks keep their original sizes: contraction of other blocks of a block tree cannot identify two distinct members of an uncontracted block. Distinct quotient rows are independent, so equality of full rows identifies precisely the merged named classes.

## 2. One external anchor finds a collapsed port exactly

Suppose F is a connected union of blocks contracted by previous moduli, and B is an already exposed block incident to this class. Exactly one original vertex p∈F is in B, the unknown physical port. Pick any named vertex w in any OTHER quotient class incident to B (not necessarily the other true port). Every incidence path from u∈F to w passes through p, so d(u,w)=d(u,p)+d(p,w).

At the next modulus q, reconstruct the internal phase quotient of F from modular distances within F. Let its invertible phase matrix be M_F on the new subcells. The vector v on those subcells, with entries ω^d(u,w) for one representative u in each, satisfies
 v = ω^d(p,w) M_F e_[p].
Thus M_F^(-1) v has exactly ONE nonzero entry. Its coordinate is the new subcell containing the port p. This remains true when the external offset has phase1, when the anchor's own class was collapsed, and when many previous moduli all missed the physical endpoint. The nonzero scalar may be unknown but never needs inversion as a distance. No distances between two different external anchors are required.

This is an exact one-column gluing repair, not an assumption that an unmarked quotient vertex has a canonical representative. If F already is a singleton, its port is known and needs no read.

## 3. Adaptive ladder and sharp universal condition

Start with all named vertices in one cell. At each odd modulus q_j:
1. For each nonsingleton unresolved cell F, ask for d mod q_j only for pairs within F. Decode its contracted internal blocks by the phase matrix.
2. For each previously exposed block incidence at F, ask for the phase vector to one recorded outside anchor. Use the above inverse to move that port to its correct new subcell.
3. Register all newly exposed internal blocks and their distinct subcells. For each block incidence choose an anchor in any other incident subcell. The data now consist of the new quotient with all old and new blocks attached to the correct cells.
The induction invariant is that the cells are exactly connected components made of original blocks whose sizes b satisfy b−1 divisible by EVERY previous modulus, and every exposed block has its original incidence set of cells. The local reconstruction and port lemma prove the induction step. At a terminal step when no original block is contracted by every modulus, all cells are singleton and all block edges are reconstructed.

In particular for every block graph with largest clique size <=B, a bank of odd moduli is universally sufficient iff lcm(q_j)>B−1, assuming arbitrary graph size. Sufficiency is the induction. For necessity, if Q=lcm(q_j)<=B−1, take b=Q+1. On 2b−1 named vertices glue two b-cliques at a fixed named articulation, and choose different partitions of the other labels into their b−1-element sides. All blocks are contracted by every modulus, so all distance phase matrices are all ones, but the named graphs differ. Even the named degree vector is identical (articulation degree 2(b−1), every other vertex degree b−1). Thus the bound on the allowable maximal clique size is exact. At fixed small N that counterexample may not fit, so no sharper fixed-N necessity is asserted.

An equivalent unoptimized full-pair decoder can be described by joint betweenness: a third vertex lies on the original block geodesic iff its images lie on the geodesic in EVERY quotient (allow equality to an endpoint). If it lies off the path, some original block on its off-path branch, or the median block where its third branch leaves, is active at at least one modulus and then detects the failure. This is immediate on the incidence tree with block contractions; adjacent vertices are exactly those with no interior third old vertex. The adaptive ladder is stronger, since it never needs those full later distance tables.

## 4. Exact modular read count and replay

At each stage after the initial full pair table, an upper budget is
 sum_{nonsingleton cells F} [binom(|F|,2)+|F| p_F],
where p_F is the number of already exposed block incidences at F. The vector term can be reduced to number of subcells after their internal phase quotient is known, and repeated anchors or unordered pairs shared by queries can be cached. No extra queries are needed for singleton cells. For q=3 followed by q=5 all blocks of size<=15 are recovered; q=5 is read ONLY in the q=3 collapsed fibers and their ports.

Exact replay of 300 deterministic pseudorandom rooted block trees with 1–7 blocks, each of size 2–15, using F4 and F16 arithmetic (primitive roots of orders3 and5). Largest example 71 words. Decode the first quotient from equal phase rows and inverse support; for each revealed block incidence store an arbitrary named anchor in another cell. Decode only internal second-phase matrices and test exactly one nonzero inverse port coordinate. Reassemble original named blocks. Zero mismatches. Checked 7,864 ports (including singleton cases); conservative later-read budget 23,093 residues versus 200,618 residues for a second full-pair table, ratio 0.1151093. This is an illustrative ensemble, NOT a worst-case saving claim. If all blocks collapse initially, a full second table may indeed be needed.

## Archive crosswalk

- [Mixed-wheel circular window decoding](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/mixed-wheel-circular-window-decoding.md): a separate modular wheel reveals only its own quotient; the port vector is the missing cross-fold relation, not another full table.
- [Linked versus separate integral overlap](https://github.com/eliottcassidy2000/math/commit/b6d53120c83e1f7f53a43bb85e5c206e6a77a03a): retaining the named reference through quotient refinement distinguishes the actual physical attachment from an unmarked field comparison.
- [Ramified Frobenius powered-read bank](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/ramified-frobenius): least common multiple of the phase orders measures the joint degeneracy, while our inverse reads only residual fibers. Distinguish this all-moduli joint test from single-read recoverability.

This is a precise finite graph gluing theorem for distance residues from marked one-bit lifts, not a claim about arbitrary tournament graphs, prime adjacency, or an absolute shtuka. It saves modular query positions and precision under the stated oracle, not necessarily the number of raw lift samples needed to implement each distance residue.

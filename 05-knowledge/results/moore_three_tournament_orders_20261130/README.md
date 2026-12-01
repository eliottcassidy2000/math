# Petersen, Hoffman–Singleton and the 50-address Moore problem

November 30, 2026. A five-vertex tournament supplies the ten **arcs** on which Petersen lives. Those ten arc objects carry a punctured Paley tournament, which supplies the fifty sites for Hoffman–Singleton. A single *unmarked* fifty-vertex tournament then recovers both Hoffman–Singleton on its own vertices and a candidate degree-57 quotient on those very same vertices. For the third step we also give an explicit graph on all 3,250 sites containing Hoffman–Singleton as an induced transversal, and identify missing contacts that cannot be filled with the current edges fixed. Existence of the degree-57 Moore graph remains open. [Original Moore-graph paper](https://doi.org/10.1147/rd.45.0497) · [Current problem and recent search](https://arxiv.org/abs/2610.04815)

| Tournament input | Graph vertices | What the decoder proves |
|---|---:|---|
| Cyclic five-tournament \(R\) | Its 10 arcs | Petersen, degree 3 and diameter 2 |
| Punctured Paley ten-tournament \(U\), on those arcs | Five states per address | Hoffman–Singleton, degree 7 and diameter 2 |
| Lexicographic product \(U[L_5]\), with \(L_5\) transitive | Its own 50 vertices | The same Hoffman–Singleton graph and its partition into five Petersen graphs, both invariant under relabeling |
| Those 50 addresses with 65 states each | 3,250 sites | A valid integer quotient; a concrete partial graph respecting it, with an induced Hoffman–Singleton transversal |

## The five-site construction fixes the ten addresses

Write \(R\) on \(\mathbb Z/5\) with arrows of differences 1 and 2. Its successor is intrinsic: of the two outneighbors of a vertex, take the one that beats the other. Up to a choice of origin, write \(b_i=(i,i+2)\) for a long arc and \(a_i=(i,i+1)\) for a short one. Join two arcs when their endpoint sets are disjoint. The ten underlying pairs and this adjacency give \(KG(5,2)\). Forgetting the directions would already give this first graph. The directions distinguish two cycles and the successor needed for the next operation.

For a directed construction of the ten-vertex tournament on these same arcs, assign field labels
\[
         b_i\longmapsto 4^i,\qquad a_{i-2}\longmapsto-4^i
         \qquad (\bmod 11).
\]
Orient \(u\to v\) if their field-label difference \(v-u\) is a nonzero square. Changing the starting point multiplies every label by the same square, so every resulting arrow is unchanged. The ten arcs now carry \(U=\mathrm{Paley}(11)-0\). The unique involution reversing all arrows is field negation. Its pairs in these coordinates are exactly the cross edges \(b_i\!\sim a_{i-2}\) of the original Petersen. The cyclic steps on the respective shores are the other ten Petersen edges. [Previous reciprocal chart](../f1_reciprocity_petersen_paley_20261130/README.md) · [Unmarked involution proof](PALEY.md)

For Hoffman–Singleton let \(R_i,S_j\) be the residue and nonresidue addresses, using the involution to index both by the *same* five-cycle. Give each address states in \(\mathbb F_5\). The two types of internal cycle take steps \(\pm1\) and \(\pm2\) respectively, and the cross match is
\[
      (R_i,x)\sim(S_j,y)\quad\Longleftrightarrow\quad y-x=2(j-i)^2\pmod5 .
\]
The common origin disappears even at the level of literal edges. Expanding the square and translating coordinates separately in the fibres gives the usual \(y'=x'+ij\) construction. The union of the two fibres \(R_i,S_i\) is an induced Petersen graph. The five such pairs partition all 50 sites. Between two different packets the edges form a perfect matching. [Hafner, Robertson's pentagon–pentagram coordinates](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v11i1r77) · [Earlier ten-address chart](../collatz48_ogg_carries_hoffs_ten_20261130/README.md)

## What tournament multiplication contributes

The prior operation is lexicographic substitution \(T[V]\). Two sites with different outer addresses follow the outer arrow; sites with the same address follow the inner tournament. Orders multiply. Its skew matrix is \(S_T\otimes J+I\otimes S_V\). [THM-1960, tournament substitution](../../../01-canon/theorems/THM-1960-tournaments-compose-from-regular-seeds-the-spectral-substitution-law.md)

There is an exact product requiring **zero edits** when the inner factor is the transitive \(L_5\). In \(U[L_5]\), two distinct sites belong to the same fibre exactly when no directed triangle contains both. Within a fibre this follows from transitivity and uniform external arcs. Across fibres the corresponding punctured Paley arc lies in a triangle: each arc of the full Paley eleven-tournament is in three directed triangles, and deleting zero removes at most one. These counts also follow by enumerating the ten nonzero differences. The order inside each recovered fibre supplies its five ranks \(0,1,2,3,4\). The ten-address decoder therefore acts directly on the 50 unmarked tournament vertices. Its output commutes with every relabeling.

If the inner factor is cyclic, its phases carry a genuine cost. An unmarked decoder is required to put the graph on the *same* 50 sites and commute with every permutation of the input. The exact distances from the two specified products to tournaments admitting such a decoder are
\[
            U[R]\ :\ 5\text{ arc reversals},\qquad
            R[U]\ :\ 3\text{ arc reversals}.
\]
For the first product all 945 perfect matchings of the ten fibres give successful five-edit patterns, with arbitrary endpoint in each fibre; they yield 193 unlabelled types. For the second, three named inter-fibre reversals mark one site in each of the five fibres. The common lower-bound mechanism is that an untouched fibre can rotate while fixing all outside vertices. Such a rotation is incompatible with degree seven and the uniqueness of a common neighbor. The transitive-factor construction explains why the exact numbers depend on the factors chosen. A different decoder uses 125 flips in \(U[R]\) to store all 125 cross edges as minority arrows and retain an action of \(C_5^2\). [Sharp edit-distance proofs and controls](FIVE-FLIPS.md) · [Minority-arrow construction and its symmetry](PALEY.md)

The concurrent product construction gives a further comparison: \(L_2[R]\) supplies the fifty-site graph up to isomorphism, and one distinguished arc reversal synchronizes its shores to recover Petersen on the literal ten addresses. Its theorem also excludes every attempt to continue to degree 57 using only a complete bipartite set of addresses with one matching in each cross pair, even with arbitrary internal graphs. [Product controls and two-shore obstruction](../moore_tournament_products_5_10_50_20261130/README.md)

## Two structures on the same fifty sites

Let \(H\) be the recovered Hoffman–Singleton adjacency, and \(P\) its block-diagonal part inside the five Petersen packets above. Let \(K\) be 1 between different packets and 0 within them. The quotient candidate of the earlier rigid-host construction now lives on the same 50 sites as \(H\):
\[
     B=2I+5P+K,\qquad B\mathbf1=57\mathbf1,\qquad B^2+B=56I+65J .
\]
Indeed \(P_0^2+P_0=2I+J_{10}\) on each Petersen packet. Between distinct packets the all-ones block in \(B^2+B\) receives coefficients \(17+17+30+1=65\). At each address the three incident Petersen edges contribute five neighbors each, the diagonal contributes two, and forty external addresses contribute one each. [Earlier rigid 50-address host and quotient proof](../moore57_petersen_packet_tournament50_20261130/README.md)

**PROVED.** The two adjacency operators have squared commutator norm \(\|BH-HB\|_F^2=30000\). The commutator of \(K\) with \(H\) vanishes since the latter has within-packet degree three and one neighbor in every other packet. For distinct packets let \(M\) be their matching. Transporting an internal Petersen edge through \(M\) cannot yield another Petersen edge: those two edges and the matching would make a square. Thus \(P_i M\) and \(MP_j\) have disjoint supports of 30 unit entries each. The twenty ordered off-diagonal blocks of the commutator each contribute \(25\cdot60\). This gives a check on using the two structures together. A common eigenbasis would lose this matching geometry.

If a completed lift contained a seed \(H\) with one vertex in each address, its remaining neighbors at the seed vertices would be prescribed by \(B-H\). Each seed would have two private neighbors in its own address, four in each of three other addresses of its packet, and one in each of 36 addresses outside the packet. No outside vertex can touch two seed vertices, by the seed's diameter two and the absence of triangles and squares. Symmetry of \(B-H\) then gives 50 private vertices and 14 vertices with no seed neighbor per address, besides its seed site. Exactly 2,400 of the 2,500 private vertices would lie away from the address of their seed neighbor. This conditional requirement sharpens the earlier bound of 2,200 for an unspecified equal-address quotient. [Earlier private-neighbor count](../120_symmetry_and_fifty_moore_addresses_20261130/README.md) · [Tower and matrix replay](tower.py)

## A concrete partial lift on all 3,250 sites

**FINITE-EXACT.** In each of the five packets, take the improved 650-vertex graph with 5,135 edges. Number its ten addresses by lexicographic two-subsets of \(\{0,1,2,3,4\}\) and its 65 sites per address from 0 to 64. Select the following site coordinate in each of the ten addresses in order:
\[
        (2,30,50,48,50,32,52,63,51,3).
\]
The ten selected vertices induce Petersen. Identify local residue slots \(x\) with \(\{x-1,x+1\}\) and nonresidue slots with \(\{x-2,x+2\}\), with subscripts taken modulo 5. On these fifty selected vertices use the quadratic matching above. This prescribes 100 inter-packet seed edges and gives the full Hoffman–Singleton transversal. Each of the 100 edges extends to a perfect matching on the corresponding pair of 65-site addresses. A further 106 pairs of addresses carry perfect matchings, while preserving the transversal. The graph has
\[
         5\cdot5135+206\cdot65=39{,}065
\]
edges, girth five, diameter four, and degrees between 22 and 26. Exactly 78,330 unordered pairs are at distance four. Each local count stays within the corresponding entry of \(B\). The verifier checks the capacity of each vertex into each address, every radius-two neighborhood for collisions, and the induced 50-site graph.

The first 100 matchings are affine in the local coordinates and contain the prescribed seed placements. The additional 106 came from bipartite matching on pairs with existing distance greater than three, rejecting permutations that carry an internal cycle edge to an internal cycle edge in the other address. The 50-address tournament determines the quotient and the seed adjacency. The two matching files supply additional data for this particular incomplete site graph and allow deterministic replay. The frozen 650-site packet is inclusion-maximal at three incomplete interfaces: each unused candidate edge there already has a path of length at most three. Adding contacts outside the packet cannot fix that obstruction. A degree-57 construction with this quotient must replace some internal contacts.

The local counting restriction is also independent of any selected chart. In an attempted complete packet there are 195 five-point neighborhoods on one 65-site address. Any two meet in at most one point. For *every* labeling as \(5\times13\), at least 167 of the 195 neighborhoods must vary in both coordinates. Thus multiplying address labels can be used literally, whereas the contacts needed above those addresses require more than independent products of coordinate relations. [Internal panel and obstruction](PANEL.md) · [Whole-graph verifier](global_panel.py)

## Reproduction

All programs run with standard Python. Execute `python3 tower.py`, `python3 five_flips.py`, `python3 paley.py`, `python3 panel.py` and `python3 global_panel.py` from this directory. The first reconstructs both 50-site readouts after relabeling; the others check the optimal-edit families, the symmetry restrictions, the partial packet and the explicit assembled graph.

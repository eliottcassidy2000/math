# The regular five-site tournament fiber has no local three-cubes

In the graph of labeled tournaments with named outdegrees (2,2,2,2,2), join two boards when one is a directed-triangle reversal of the other. This is the first order where a rooted triple of incident moves can fail to extend to a three-cube. In fact **all ten triples at every root fail**, though each pair extends to a square. The adjacency spectrum is

    +5, -5 (one each); +sqrt(5), -sqrt(5) (six each);
    +1, -1 (five each).

## The spectrum from squares and converse

Every regular five-site tournament is isomorphic to the cyclic interval board on Z/5. One direct check: choose a root and order its two outgoing neighbors and two incoming neighbors by their mutual arcs. The outgoing pair needs cross-shore row sums 1,2; the incoming pair needs incoming cross sums 2,1, fixing the cross matrix uniquely. An automorphism fixing the root fixes each of its internally ordered pairs, so the automorphism group has size at most five, exactly five by rotation. The labeled fiber therefore has 24 boards.

Parity of the arc bit mask makes its move graph bipartite (a reversal toggles three bits). Each side has 12 boards by regularity of degree five (there are five directed triangles). The peer's [unique-square theorem](https://github.com/eliottcassidy2000/each-problem/commit/d4bb85334f9f63c03fa17d0e3223ccfded235539) gives exactly two common neighbors for each pair joined at distance two, and the ten pairs of distinct root moves yield ten distinct distance-two boards. The only remaining board on the same parity side is the converse: it is in this fiber, changes all ten arcs, and cannot be reached in two moves.

Writing B for the bipartite off-diagonal adjacency block and C for the permutation matrix of the six converse pairs on its row side gives
    BB^T = 3I + 2J - 2C.
The constant line has eigenvalue 25, the converse-even orthogonal complement has eigenvalue 1 in dimension five, and the converse-odd space has eigenvalue 5 in dimension six. Taking the signed square roots proves the spectrum. In particular the exact nonlazy top spectral gap is 1-1/sqrt(5), though the walk is periodic.

## Two literal cubic obstructions

Number bits 0 to 9 in lexicographic pair order 01,02,03,04,12,13,14,23,24,34, with a one marking the arc from larger to smaller. Use the interval root mask 76, where steps 1 and 2 point forward mod 5. Its five legal triangles, in cyclic order under arc sharing, are
    013, 023, 024, 124, 134.
Rotation acts transitively on triples inducing a two-edge path in this overlap cycle and on triples inducing one edge with an isolated vertex. So only two representatives need checking.

For either representative, take the three neighbors corresponding to the root moves. Complete each pair to its unique square, and list all neighbors of the three resulting square corners. The prospective opposite cube vertex must be common to all three lists:

    root moves 013,023,024; square corners 217,355,710
    217: 105 202 467 697 725
    355: 105 298 326 467 739
    710: 202 326 725 739 918

    root moves 013,023,124; square corners 217,313,410
    217: 105 202 467 697 725
    313: 105 284 298 697 821
    410: 202 284 298 467 918

Both intersections are empty. Each entry is obtained by toggling the three bits of a directed triangle; a triple i<j<k is directed exactly when bits ij and jk agree and bit ik differs. This gives a small independent replay. The classifications are valid at every root by relabeling. Orders at most four have at most two directed triangles (the regularized score count or a direct four-vertex check), so cannot supply such a triple in the first place.

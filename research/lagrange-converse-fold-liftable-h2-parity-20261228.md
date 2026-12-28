# Order-seven converse folding: the parity defect precedes the flag fill

Let X be the unmerged tournament edit metagraph's flag complex and Y the flag complex of its converse-folded graph. Between them let L be the image subcomplex: a simplex of Y belongs to L iff one can choose one representative from each orbit and make those representatives pairwise adjacent in the original graph. The [fold map](https://github.com/eliottcassidy2000/each-problem/commit/2510b5bf3d2fa62ccc18af496ed51d68899b40f4) factors simplicially as X -> L -> Y.

At tournament order seven, the pair (Y,L) satisfies

    H_3(Y,L;Z)=0,    H_2(Y,L;Z)=Z^135,    H_1(Y,L;Z)=0.

Thus H2(L) injects primitively into H2(Y), and the torsion in coker[H2(X)->H2(Y)] is exactly the torsion in coker[H2(X)->H2(L)]. In particular the index-two defects in the full fold cannot be detected by the coefficients on unliftable triangles, even if all 161 such triangles are retained. This localizes the defect to the liftable subcomplex, without selecting particular torsion generators inside it.

## Local lift test

For a clique of orbit vertices, choose one sign variable for each nonsingleton orbit. A given pair of nonsingleton orbits either admits all relative sign choices or imposes one signed equality, by simultaneous converse invariance. Pairs involving singleton orbits impose no restriction. The clique lifts iff the graph of imposed equalities is balanced, meaning their product is positive around every cycle. Equivalently, propagate signs from a root within each connected component of the imposed graph. In particular a triangle fails to lift exactly when all three pairs force constraints and their product is negative. A tetrahedron with all faces liftable could still fail, through a negative constrained 4-cycle with both diagonals unconstrained; the exact census below checks for this.

## Exact small relative calculation

All vertices and edges lift, so C1(Y,L)=0. Use unliftable triangles as row basis and unliftable tetrahedra as columns, with alternating boundary signs. At order seven there are 456 original classes and 272 folded classes. There are 161 unliftable triangles and 83 folded tetrahedra. Of these tetrahedra 57 lift, 26 do not lift, and all 26 have at least one unliftable face. The resulting 161-by-26 integer matrix eliminates with 26 unit pivots and no remainder. This proves both displayed relative groups, with no full-complex homology elimination. At order six, a control gives 56/34 classes, 29 unliftable triangles and 38 tetrahedra, of which 10 lift. Two unliftable tetrahedra have all faces liftable, and the 29-by-28 relative boundary has 20 unit pivots and zero remainder.

Replay pseudocode (all orientations and arithmetic exact):

    encode bits for pairs (i,j), 0<=i<j<n, indexed by j(j-1)/2+i
    enumerate isomorphism representatives by marking the entire relabeling orbit of each unseen mask
    for each representative add its named one-bit neighbors, reduced to representative IDs
    fold IDs by the involution induced by complementing the entire mask
    enumerate triangles and tetrahedra in the simple folded graph
    for each clique check liftability by trying its at most 2^4 choices of representative IDs
    for each unliftable tetrahedron:
        list its ordered faces; add signed entry (-1)^i only if face i is unliftable
    repeat until no unit remains:
        pick any +/-1 entry, clear its row by exact column additions
        delete its row and column and count one pivot
    check that the remaining matrix is zero

For the order-seven claim, the relevant long exact sequence now gives a primitive injection: the quotient of H2(Y) by H2(L) is a subgroup of the free group H2(Y,L). Factoring out the source image preserves that free quotient, proving the torsion identification. Projection to relative chains records exactly the coefficients of the unliftable faces modulo the relative tetrahedron boundaries; it annihilates that torsion. The same non-detection holds after reducing modulo two for integral defect representatives.

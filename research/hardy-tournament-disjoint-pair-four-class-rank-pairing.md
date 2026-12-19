# The disjoint-pair tournament read: exact four-case table and adjacent-size rank pairing

[Fermat's odd-size cut/cycle calculation](https://github.com/eliottcassidy2000/math/blob/a22ffcddeb590264a94224df822f3f070b1b88c5/research/fermat-cubic-parity-petersen-metagraph-cut-cycle.md) explains why the read at n=3 vanishes while Petersen at n=5 keeps every cycle direction. The same identity determines the full even-size side and pairs each even size with the next odd one.

Put E=F₂^{binom(n,2)} on unordered labeled pairs, N=binom(n,2), j=the all-edge vector, B=the vertex incidence map, K=BᵗB and J=jjᵗ. Let A be adjacency on disjoint pairs, i.e. apply it to the difference mask of two labeled tournaments. Then A=I+J+K. Over F₂, B Bᵗ=(n mod 2)I+J_vertex, Bᵗ kills the constant vertex vector, and consequently K²=(n mod 2)K. Also Kj=0 since Bj=(n−1)1, so KJ=JK=0. It follows that

    A²=I+(N mod 2)J+(n mod 2)K.

This is the exact projector onto the recovered space: A³=A. Indeed for odd n, AK=0 (or use K²=K), and when N is odd, AJ=0. The result in each congruence class is:

    n mod 4    erased modes                                 rank
        0      none                                         N
        1      all cut flips                                N−n+1
        2      just the all-edge (converse) mask             N−1
        3      all cut flips plus the all-edge mask          N−n

For the even rows, A² is I or I+J; in the second case A kills j and recovers every even-sum mask. For odd rows, K is the projection to cuts, and J vanishes on cuts. When N is odd, j belongs to the cycle space and J projects onto its line, accounting for the one extra erased mode. In all four rows the read inverts itself on the recovered space. At n=4 the involution is literally the map to opposite tetrahedron edges, not the odd-size cycle quotient. At n=6 the kernel is only the single converse bit, not the four-dimensional ambiguity of the n=5 Petersen read. No statement about unmarked isomorphism follows from arbitrary mask recoverability.

## Why the rank pairs from even size to the next odd one

For any even n, embed each n-label edge mask x into the cycle space on n+1 labels by putting the incidence vector Bx on the new apex edges. This is a bijection: the old vertices must have even degree, and the sum of Bx is zero so the new vertex is then even too. Apply A_(n+1) to this completion and keep only its old-edge coordinates. The result is exactly (I+J)x: on an old pair i,j, the new disjoint edges contribute (Bx)_i+(Bx)_j, cancelling the K term. Thus the older parity of the number of pair coordinates alone determines whether one extra direction is lost. The rank agrees with A_n for every even n, including the small n=4→5 case: both ranks are six, but their lost spaces differ.

In particular the 3→5 odd-size transition is surrounded by an exact rank plateau: the first odd nonzero read is not the first nonzero read. Its novelty is losing exactly cuts rather than reading all pairs. This is a property of a labeled Boolean adjacency operator, not a Fermat-prime criterion.

Replay: direct binary rank elimination on all disjointness matrices n=3,…,30 agrees.

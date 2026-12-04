# The harmonic 58-label scaffold and the repair barrier

This extends [the build-or-obstruct packet](https://github.com/eliottcassidy2000/math/commit/d02f77e59b240a29d719dce2eb4fb899b6cb8138). It gives a different construction on the same 58-label matching design, not a continuation of the earlier 114 locked rows. It neither constructs nor excludes a degree-57 Moore graph. Even the existence of the 58-coclique is a hypothesis of this route.

## 1. An exact geometric scaffold

On the projective line over an odd field of size q congruent to 3 mod 4, take unordered pairs e as vertices. Let t_e be the unique nonidentity projective involution fixing the two entries of e. Join e to f when t_e exchanges the entries of f. Conjugating e to {0,infinity} gives t_e(x)=-x. Its neighbors are f_a={a,-a}; t_(f_a)(x)=a²/x, so the rule is reciprocal. Adjacency is equivalently commutation of distinct split involutions: an involution commuting with t_e preserves its fixed pair and must swap it unless it equals t_e.

Two distinct neighbors f_a,f_b have involution product x -> (a²/b²)x. This ratio is neither +1 nor -1 (the latter is not a square), so they do not commute. This rules out a triangle through e. Any common neighbor of f_a and f_b centralizes their product, fixing 0 and infinity individually since swapping them would invert the ratio. Its involution is therefore t_e, ruling out a square. Each neighborhood is a perfect matching on the labels outside e. See [Tranchida on the underlying PGL involution geometry](https://doi.org/10.2140/iig.2025.22.25).

At q=7 this is exactly the named-duad part of the eight-label Hoffman–Singleton calibration. In the standard five pentagons and five pentagrams construction, the B list (0,2,7,19,21,24,28,44) maps to (0,1,2,3,5,4,6,infinity). The verifier tests all 378 pairs of duad vertices against the physical graph, not just the edge count. [Brouwer's construction description](https://aeb.win.tue.nl/drg/graphs/Hoffman-Singleton.html).

At q=59 delete labels 0 and infinity and all duads containing them. Put B=F_59^× and let H be its 1,653 duads. The 29 duads e={x,-x} lose one contact each (with {0,infinity}); the other 1,624 lose two and have degree 27. There are 22,330 old C contacts, 96.49% of the 23,142 required in a completion. The 29 opposite duads also form one U row: any two had their unique two-step route through the deleted duad and were nonadjacent. On all 1,712 vertices, including the B-H incidence and this U row, the verifier checks girth at least five and 25,665 edges.

## 2. First insertion costs ten deletions; full repair costs at least 783

A flag is (e,x) with x outside duad e. Each new contact between disjoint duads occupies four flags (two at each end); each removed old contact frees four. A new contact's charge is the number of its four flags occupied in the untouched scaffold.

The census of charges 0,1,2,3,4 over all disjoint nonedges gives (29,0,7830,162864,1079757). The crucial first two entries also have an algebraic proof. For e={x,y}, put s=x+y and p=xy. If s=0 it has no free flags. Otherwise the two free labels are s/2 and 2p/s, the original partners of infinity and zero. In particular, the product of the two free labels is p. If an endpoint uses both its free flags and the reciprocal end uses at least one, the products at the two ends are identical; the other reciprocal flag then agrees too. So charge 1 is impossible. Charge 0 reduces to requiring the new pair's sum s' = s/2+2p/s to satisfy s'/2=x or y. Substituting s'=2x gives (x-y)(3x+y)=0, hence y=-3x, and conversely. Swapping x and y gives the same class. In F_59 its scaling orbit has 29 members: represented by ({1,39},{20,58}), with the half-turn interchanging its ends. Alternatively there are 58 ordered choices of a duad e of the form {x,-3x}, each giving precisely one reciprocal partner.

In any full repair let D be the number of old contacts absent from the result. Exactly D+812 new contacts are then present. At most 29 have charge zero, and all others have charge at least two. Their old-occupied flags are all distinct and must be freed, so
     
    4D >= 2(D+812-29), whence D >= 783.

Thus any full repair adds at least 1,595 new contacts and preserves at most 21,547 old ones. This result holds even if the existing U row is discarded, and does not use short-cycle constraints for the final graph. The high percentage of contacts in the scaffold does not imply a completion can be obtained with a small local patch.

Separately, individual insertion demands at least ten deletions, with or without the U row. A candidate edge first requires removal of old neighbors of either end using one of the other end's labels. After these mandatory deletions, every remaining path of length two or three between the endpoints must lose an edge. Those paths have disjoint edge sets in a girth-five graph, and paths via B are already killed by the mandatory deletions. For paths via U, a length-two path is uneditable and a length-three path has one editable C edge. The verifier checks 21,581 scaling orbits and a literal ten-deletion witness that inserts {1,2}~{39,49} while keeping U. This is the minimum cost of a first insertion, not a lower bound on the number of intermediate moves of a trade search.

## 3. A completed second matching bank determines the U graph

Suppose C and the complete bank of 1,539 U rows are supplied. They satisfy the pair constraints of the prior packet, in particular any two U matchings share at most one duad. For each u let S_u be the 812 duads not in its row or in any C-neighborhood of its row. If a completion exists its 28 U-neighbors partition S_u into their 29-duad rows. Any other row meets each of these in at most one duad, so cannot itself lie inside S_u. There must therefore be exactly 28 eligible rows; take all of them, then verify partition, reciprocity and girth. There is no further choice to search.

This also shows that symmetry of both earlier banks automatically extends. In particular no completion may preserve the order-29 scaling symmetry of these banks. In fact an order-29 automorphism of a degree-57 Moore graph is impossible: it fixes a vertex because 3250 is 2 mod 29. Every fixed vertex has 28 or 57 fixed neighbors. If it has 57, uniqueness of common neighbors and diameter two force every vertex fixed. Otherwise the fixed graph is 28-regular and still has diameter two, since unique paths of length two between fixed vertices are fixed. This is a degree-28 Moore graph, impossible by the Hoffman–Singleton degree condition. This symmetry obstruction does not rule out preserving the scaling symmetry of C alone and breaking it in the second bank.

## 4. Spectral rejection tests for a proposed pair of completed banks

Write N for the B-H incidence, T for the H-U incidence, C for H-H and D for U-U. On W_H=ker N (dimension 1595) and W_U perpendicular to the U constants (dimension 1538), the full adjacency has eigenvalues 7 and -8 of multiplicities 1671 and 1462. To see this, the full multiplicities are 1729 and 1520. The quotient on the three cell constants has eigenvalues 57,7,-8. The 57 label differences and their H images contribute 57 of each nontrivial eigenvalue: on each pair the characteristic polynomial is x²+x-56, since NN^T=56I+J, NC=J-N and NT is the all-ones matrix.

On the two reduced spaces the block identities are

    TT^T = 56I-C-C²,     T^T T = 56I-D-D²,     CT+TD=-T.

A nonzero singular direction pairs an eigenvector of C of eigenvalue λ with one of D of eigenvalue -1-λ; each such 2-dimensional block contributes one 7 and one -8. Write x_7,x_-8 and y_7,y_-8 for the endpoint multiplicities on the respective reduced spaces. The other directions are exactly the unpaired endpoints. Subtracting dimensions gives x_7-y_-8=133 and y_7-x_-8=76. In particular C needs at least 133 independent 7-eigenvectors (and D needs at least 76). The full rank of T is at most 1+1462=1463. In the U packing stage the compatibility graph R has TT^T=27I+R, so R needs eigenvalue -27 with multiplicity at least 190. These are tests on completed banks, not requirements that the partial scaffold already pass.

The two known obstacles now act at different levels: the harmonic scaffold needs extensive changes before its first bank is complete, and a finished first bank can be rejected by a spectral test before tackling the 1,539-row decomposition. For any first and second banks that do pass, the final stage is deterministic.

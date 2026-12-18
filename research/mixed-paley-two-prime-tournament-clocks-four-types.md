# Four mixed tournament clocks for any two distinct primes 3 mod 4

Extend the [3q uniform classification](./first-25-mixed-tournament-clocks-3q-uniform-automorphisms.md) to 7≤p<q, distinct primes both 3 mod 4. Exactly four unmarked maximally odd-multiplier-symmetric tournaments occur at pq. The proof does not use squarefree circulant isomorphism.

Let A and B be the Paley adjacency matrices, T transpose, and J the all-ones matrix. Normalize the two axial signs to positive. Choosing the two other signs gives the two lexicographic orders and the two mixed matrices, obtained from one another by exchanging p and q:

    M = A⊗I + I⊗B + (J−I)⊗Bᵀ.

Within each q-coordinate block the tournament is Paley(p). Between two blocks the minority arrows match equal p-labels, in the Paley(q) direction; all remaining arrows point the other way.

Put a=(p−1)/2, b=(q−1)/2, α=(p−3)/4, β=(q−3)/4 and C=pβ+a. The mixed common out-neighbor counts for a pair are:

    same q-coordinate: (p−2)b+α
    same p-coordinate, distinct q-coordinates: C
    both coordinates differ: C or C+2.

For a given vertex, its outgoing set in a q-layer other than its own is either a singleton or the complement of that singleton. For distinct q-coordinates exactly β unmarked layers are of the singleton/singleton kind and β are of the complement/complement kind. The remaining b unmarked layers have one of each kind. For equal p-labels those three categories contribute respectively β,(p−1)β,0, and the two marked layers contribute a. For different p-labels they contribute 0,(p−2)β,b. In the two marked layers, the test is either “intersect the out-neighbor set with the other label” or “exclude the other label.” Since the two directions of a Paley(p) edge are complementary, those layers together contribute a−1 or a+1. Now (p−2)β+b+a−1=C. For equal q-labels there are b complement/complement layers and one marked layer giving α, proving the first row.

The first count exceeds C by (p−4)β+p−3−α, which exceeds 2 for p,q≥7. So maximum-score pairs recover exactly the q-coordinate blocks. The mixed maximum is strictly less than both lexicographic maxima pb+α and qa+β: the gaps are q−1 and q−1−(q−p)/4. The same comparison holds with the primes exchanged. For either of the two lexicographic orders, max-score pairs also recover its blocks (cross-block score is smaller). The block sizes distinguish the two lexicographic types and separately distinguish the two mixed types. Thus the four rules remain distinct even after arbitrary relabeling. Together with the 3q result this covers every pair of distinct primes 3 mod 4.

For a mixed tournament the minority perfect matchings force every block permutation on the inner labels to be the same. Thus its full automorphism group is Aut(Paley(p)) × Aut(Paley(q)). For the lexicographic cases the block permutations are independent; the orders are |Aut(Paley(p))|^q|Aut(Paley(q))| and its exchanged value. This explains the mixed-clock automorphism loss as a synchronization constraint and not as a numerical property of 21 alone.

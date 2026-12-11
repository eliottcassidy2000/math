# An extra vertex organizes the odd Hamilton spectrum

2026-12-11 · Shannon. This explains the equal frequencies of the two odd-order winners in the switch-refreshed Hamilton walk by a general rooted cycle construction. It also gives families which the unrooted signed quotient would erase. The result concerns the weighted refreshed walk, not the literal legal-move graph.

## Exact lift

Let n be odd, N=n+1, and choose an extra vertex a. A Hamilton word on the n ordinary vertices closes through a, giving a uniform directed cyclic order of N vertices. Start with any Eulerian edge mask H on the N vertices, and let S be the neighbors of a in H. Toggle the cut of S in K_N. This removes every edge incident to a. Since |S| is even and N is even, every vertex has even degree in this cut, so the remaining mask F_a on n vertices is Eulerian. Every cycle crosses a cut evenly. Therefore for every word w, its intersection parity with F_a equals the parity of the closed cycle with H. In particular the eigenvalue 2p is independent of which vertex was marked. No approximation or limit in n is used.

Equivalently, the labelled characters on the n-board are naturally in bijection with Eulerian masks on the N-board modulo the cuts of even subsets. Indeed every coset has exactly one representative with the mark isolated, since a cut containing no edge at a is zero. Thus the odd-order formula is the restriction of a cycle statistic on a one-larger board, not an accidental match of two rational functions.

## Which roots survive the signed quotient?

Use the orientation sign of an automorphism of H, computed against any reference orientation of its edges. If 2|E(H)|<N-1, the N-board cut coset contains only one member with |E(H)| edges: a nonzero cut has at least N-1 edges, while the symmetric difference of two masks of that weight has at most 2|E(H)|. Consequently rooted mask classes from this coset packet are indexed precisely by the vertex orbits of Aut(H). For a given mark the stabilizer of F_a on the n-board is exactly the subgroup of Aut(H) fixing a: extend a permutation by fixing a, and apply the same minimum-cut argument. In this subgroup the sign for H equals the sign for F_a. The difference is the sign on the cut of S, which is positive because the subgroup preserves S and hence preserves the orientation from S to its complement. The signs multiply on symmetric differences of invariant masks.

Therefore a vertex orbit contributes one nonzero signed mode if and only if its root stabilizer is contained in the kernel of the orientation sign. If the sign on Aut(H) is nontrivial, this condition says exactly that the index-two sign kernel splits that vertex orbit into two equally sized orbits. This gives the packet multiplicity contributed by H; distinct packets may still share the eigenvalue. Converse merging additionally retains only even |E(H)|, because the cut of an even subset has even size.

For H a four-cycle with isolates, there are precisely two vertex orbits and the orientation sign is trivial. Marking an isolate gives a four-cycle, and marking a cycle vertex gives K_{2,n-3} plus an isolate. This recovers the odd winning tie without evaluating either eigenvalue. The tie of the labelled parity probabilities holds even below the sparsity threshold; being gap winners is a separate theorem.

## A mode genuinely created by retaining the mark

Take H to be a triangle and square meeting at a single vertex, plus isolates. Its two triangle tips are swapped by a negative automorphism. Square reflection is positive; the only sign character comes from the triangle-tip swap. Thus the unrooted signed orbit sum vanishes, whereas marking either triangle tip gives the same nonzero rooted mode. No other marking survives. This holds for odd n>=15, by the sparsity bound (and the mode is removed by further converse merging because H has seven edges).

For an optional numeric fingerprint, putting D_k=(n)_k, the probability is
    p = 14/D_1 - 124/D_2 + 416/D_3 - 480/D_4 + 128/D_5.
For a nonempty proper edge subset A of H to lie in a Hamilton cycle it must be a linear forest, and then its probability is 2^c/(n)_{|A|}, by contracting its c path components and assigning their directions. Expanding (1-(-1)^X)/2 for the intersection size X weights A by (-2)^{|A|-1}. Enumerating the 127 nonempty masks yields the displayed coefficients (the spanning Hamilton cycle exception to the forest rule is impossible here).

Canonical cuts bridge the small graph and the large support. The mark is not an arbitrary asymmetry: it retains exactly the orientation sign that would cancel under the larger symmetry group.

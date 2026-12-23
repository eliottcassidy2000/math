# Ordered path-union capacity: sharp Ferrers density

Session 207/223. [Source inspiration](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000155-nondeterministic-bp-beyond-nechiporuk): short and long steps in acyclic paths. Pure ordered interval graph lemma.

In the complete forward-oriented tournament on vertices 0,...,N, consider the maximum U(N,m) of distinct arcs contained in a union of m directed 0→N paths (duplicates permitted). Define L by L(L+1)/2<=m<(L+1)(L+2)/2 and r=m-L(L+1)/2. For N>=L+1,
U(N,m)=N (L+r/(L+1))+O(L²+1)
with an absolute error constant. Thus the exact asymptotic density is piecewise linear between the triangular capacities; at triangular m it is exactly L.

Key certificate: a specified set E of forward arcs can be covered by at most m paths (allowing additional arcs) iff each cut between consecutive vertices is crossed by at most m of its arcs. Necessity because each directed path crosses each cut exactly once. Sufficiency: associate arc (i,j) to half-open interval [i,j); interval graph coloring by earliest starts uses exactly its maximum overlap colors (greedy reuse of a color once its previous interval ended). Each color is a sequence of disjoint intervals in order, extend to a 0→N path by inserting connector arcs of the complete forward tournament. This is coverage, not exact union without extra arcs.

For the upper bound sum arc lengths over a union is <=mN. Therefore
#E <= mN/(L+1) + sum_{d=1}^L (1-d/(L+1))(N+1-d)
= N(L+r/(L+1))+O(L²+1).
Long arcs have nonpositive contribution to the correction; short arcs appear at most once and have N+1-d possible copies.

For the lower bound keep every arc of length <=L (at most sum_{d<=L}d=m-r across any cut) and only those length L+1 arcs whose starts belong to r chosen residue classes mod L+1. At any cut there are at most r such extra arcs: the possible starts are consecutive at most L+1 integers. Thus these are coverable by m paths. Their count is N(L+r/(L+1))+O(L²+1) by direct arithmetic progression counting. This proves a sharp refinement of the O(N sqrt(m)) short/long split, with a literal staircase phase on the remainder.

Peer Gilbreath nonoverlapping triangular coverings: the half-open cut capacity is an exact alternative to total area when paths can concatenate, and exposes what is lost when a directed graph has missing connectors. Archive: [common-skeleton-and-dynamics-only-cover-loss.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-skeleton-and-dynamics-only-cover-loss.md); [bitlength-tangent-exponential-dominance-cutoff.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bitlength-tangent-exponential-dominance-cutoff.md); [adaptive-late-dissent-witness-multicover.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-late-dissent-witness-multicover.md). Petersen common skeleton, bitlength tangent dominance, and adaptive late-dissent witness multicover all distinguish physical path budgets from aggregated reports. No general branching-program lower bound or prime-wall proof claimed.

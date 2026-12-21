# Anticompleteness partitions the induced Hoffman–Singletons of a degree-57 Moore graph

This is conditional on a degree-57 Moore graph. It only assumes **one** induced Hoffman–Singleton subgraph, not an existing mass-fifty equality pair. Its anticomplete remainder has 700 vertices and is 7-regular, and all its components have size divisible by 50. The anticomplete Hoffman–Singletons are exactly its 50-vertex components. Consequently, on all induced Hoffman–Singletons, being equal or disjoint and anticomplete is an equivalence relation. Its classes have at most 15 members, and none has exactly 14.

## Single-shore decomposition

Fix an induced Hoffman–Singleton P. Each exterior vertex sees at most one P-vertex, because two P-vertices already have distance at most two inside P. Thus the 50·(57−7)=2500 contacts use 2500 distinct outside vertices R. Let X be the remaining 700 vertices. Every x in X needs one common neighbor with each p in P; these are 50 distinct R vertices. It has no neighbor in P, hence it has exactly seven neighbors in X.

For a marked vertex r in R with unique P-neighbor p, potential R-neighbor rows correspond precisely to the 42 vertices p' nonadjacent to and distinct from p. For these p' the path r→p→p' does not exist and their unique common neighbor with r has to be in the row of p'. The rows p itself and the seven neighbors of p are forbidden by triangle-freeness and uniqueness, respectively. Thus r has 42 R-neighbors and 14 X-neighbors.

Put B for the R-by-X incidence and C for adjacency of X. The same argument as in the [two-shore Latin resolution](https://github.com/eliottcassidy2000/math/blob/0fdb05857b611fb5c00d0e3bf0ac176578801378/research/lagrange-moore-far-equality-rectangle-latin-resolutions.md) gives BᵀB=56I+J−C−C². For a component K of size s its indicator h obeys C h=7h, hence BᵀB h=s·1. The entries of Bh sum to 50s and have squared norm s², so Cauchy–Schwarz over 2500 rows is an equality. Each r therefore has exactly s/50 neighbors in K. In particular s is a multiple of 50.

## Equivalence classes and the missing size

Any induced Hoffman–Singleton anticomplete to P lies in X. Each of its vertices already uses all seven of its X-neighbors inside that induced subgraph, so it is one whole component. Conversely a 50-vertex component is 7-regular of girth at least five, and its radius-two neighborhoods attain the order-50 Moore bound, so it is Hoffman–Singleton. Hence any two different anticomplete partners of P are themselves anticomplete. Symmetry and this local clique condition give the equivalence relation.

There are at most 14 components of size 50. If there were exactly 13, the remaining vertices would have total size 50, necessarily giving one more component of that size. Hence the class of P can have size 15 but not 14. A class of size 15 is precisely the [fifteen-axis assembly extreme](https://github.com/eliottcassidy2000/math/blob/4ce08067f47c3b453eff2127ba296dfeb85e1ea1/research/lagrange-moore-fifteen-axis-net-reconstruction.md). In particular a single mass-fifty relation in the positive eigenspace can be studied by first finding these classes; their signed pair differences span exactly c−1 directions per class of c disjoint components, with no claim of independence across different classes.

No induced Hoffman–Singleton, nontrivial equivalence class, or Moore graph is asserted to exist.

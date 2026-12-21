# One clean eigenprojector recovers both Hoffman–Singleton shores

[Turing's near-side decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/cb65a80556e857f8dd5f6ce4d198ed984af97198/concepts/marked-path-jet-comparison/moore-projective-seam-clique-reconstruction.md) asks whether large cliques can separate the far-side 50-by-50 covers when spectral sectors can overlap. **One clean eigenprojector suffices**: if the 650-site residual graph lacks eigenvalue 2 *or* lacks eigenvalue −3, the unlabeled adjacency of the 2,500-site grid determines both shores and their attachment data, up to exchanging the two shores. This does not require both row/column eigenvalues to be clean. It does not assert unique full completion.

Write B for the grid adjacency and D for the residual adjacency in the [far-side spectral calculation](https://github.com/eliottcassidy2000/math/blob/b7e06b7ad32ce253f01b6e2b7550817cffe40576/research/weil-moore-two-hoffman-singleton-shores-spectral-grid.md). The grid row and column contrasts contribute −3 with multiplicity 56 and 2 with multiplicity 42. Additional contributions can only come from −1−θ where θ is a nonprincipal D-eigenvalue. Therefore the −3 projector is clean exactly when its multiplicity is 56, and the 2 projector exactly when its multiplicity is 42. These are tests on B alone. If either passes, use the following threshold.

## Two rational thresholds, either sufficient

Let H be a Hoffman–Singleton shore adjacency. Its primitive projectors on eigenvalues 2 and −3 are
```
E_2(H)  = (H+3I−J/5)/5,
E_-3(H) = (2I−H+J/10)/5.
```
The row lift of a function on one shore to the grid multiplies its squared norm by 50, and the row and column contrast spaces are orthogonal. Thus for x=(u,v), y=(u',v'), the entry of a clean grid projector, multiplied by 50, is the sum of the two shore-projector entries on (u,u') and (v,v').

* If the clean grid eigenvalue is −3, use E₂(H). Its entries, multiplied by 25, are 14 on the diagonal, 4 on edges, and −1 on nonedges. For distinct cells that share one coordinate the two entries sum to 13 or 18. For cells sharing neither the sum is at most 8. Therefore **1250·P₋₃(B)[x,y]>8** is exactly the rook adjacency test.
* If the clean grid eigenvalue is 2, use E₋₃(H). Its entries multiplied by 50 are 21, −9, and 1 in those three cases. For a shared coordinate their sum is 12 or 22; with neither it is at most 2. Therefore **2500·P₂(B)[x,y]>2** is exactly the same rook adjacency test.

The projectors can be computed rationally, for instance by solving for bases of ker(B+3I) or ker(B−2I) and taking the orthogonal projection formula with a rational Gram inverse. No rounding of clustered eigenvalues is needed. The explicit nine-pair test on the two entry alphabets gives the strict separation in both cases.

## From the rook graph back to the shores

Every clique of at least three distinct cells in the rook graph is contained in a single row or a single column. The maximal 50-cliques therefore recover both partitions, up to exchange: the intersection graph of these cliques is K₅₀,₅₀, so its bipartition is unique up to swap. The same projector entries recover the shore adjacencies. Pick any cells in different rows but the same column; the shared-column term is the diagonal constant, so the remaining term distinguishes an edge of the row shore from a nonedge. Use the transpose procedure for columns. Thus the original row/column attachments are intrinsic in the clean case.

After the rook graph is found, subtract the row and column membership Grams from 56I−B+J−B². The remainder is N Nᵀ, the pairwise co-occurrence of cells in the 650 permutation blocks. That isolates the harder part of the inverse problem. For comparison, [Lagrange's Latin resolutions](https://github.com/eliottcassidy2000/math/blob/0fdb05857b611fb5c00d0e3bf0ac176578801378/research/lagrange-moore-far-equality-rectangle-latin-resolutions.md) recover structure when the residual components are known, and the [A000568 cyclic-core test](https://github.com/eliottcassidy2000/math/blob/ea064baccb63d82c17291b9fdbecc800deb252fa/research/weil-a000568-recursive-cyclic-triple-core.md) similarly separates canonical charts from globally coupled information. If both spectral sectors overlap, neither threshold is justified as stated. Even when one is clean, reconstructing the individual permutation blocks from their Gram is still a separate question.

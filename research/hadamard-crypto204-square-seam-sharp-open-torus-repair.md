# Exact open and toroidal square-seam repair tariffs

2026-12-23. Rotation 204. Pure finite matrix geometry from the overview's distinction between local checks and global constraints; no construction of a testable code or cryptographic primitive.

Let X be an m×n binary matrix. Its distance Delta(X) is the minimum number of individual cells that must change to make it additive, i.e. X_ij=a_i+b_j over F2. Write E_open for the count of violated adjacent 2×2 square equations (sum of four corners nonzero), with no wrap, and E_tor for the count with wrap in both coordinates, counting each named cyclic square. Assume m,n>=2.

**Open theorem:** Delta<=floor(m/2)floor(n/2) E_open, with sharp constant at every m,n.
**Toroidal theorem:** Delta<=floor(m²/4)floor(n²/4)/(mn) E_tor. For both m,n even this constant mn/16 is sharp.

## Rank-one rectangle lemma
For any binary column u and row v, Delta(u v^T)=min(wt u,m-wt u) min(wt v,n-wt v). Proof: after choosing the column additive shift b, optimize the row shifts separately. Rows of the two u-types require distances d([b],[0]) and d([b],[v]) in the quotient of the row Hamming cube by complements. That quotient has a metric, so their sum is at least d([0],[v])=min(wt v,n-wt v). Multiplying by the smaller of the two row-type counts gives the lower bound. Choose b to match the more frequent type and independently complement the smaller type's rows to attain it.

## Open grid
The adjacent mixed difference map has kernel exactly additive matrices, by summing differences along rectangles. A basis syndrome (one broken square at the cut after row i and column j) is realized by the quadrant indicator matrix 1[row>i]1[col>j]. Its minimum repair weight, by the lemma, is min(i,m-i)min(j,n-j). XOR the minimum representatives of all broken squares: their local syndromes sum to the original syndrome, so the result differs from X by an additive matrix, and its support size is at most the sum of the individual repair weights. Thus the sharp bound follows, attained by a single central square defect. This is literal integration of a Young corner, not a pointwise bound alone.

## Wraparound grid
Choose a reference row r and column c. The correction Y_ij=X_ij+X_ic+X_rj+X_rc differs from X by an additive matrix. Express Y_ij as the sum of the named mixed differences on any cyclic rectangle formed by a shortest arc from r to i and a shortest arc from c to j; both choices of a tied half-circle route give the same parity by cancellation around the full cycle. Therefore wt(Y) is at most the number of incidences of broken squares in all these rectangles.

Average over independent uniform r,c, and average over tied shortest routes with equal probabilities. For uniform ordered endpoints on a cycle of length m, the mean shortest path length is floor(m²/4)/m, and by rotation invariance a given directed seam edge (regarded unordered except as a named cell boundary) is included with probability floor(m²/4)/m². Same for n. For a single broken square the expected number of rectangles containing it, over all mn output cells and random reference, is floor(m²/4)floor(n²/4)/(mn). Add over E_tor and choose a reference at most average. Since Delta<=wt(Y) for each reference, the bound follows.

When m,n even, choose a matrix that is one on exactly one contiguous half-row × half-column rectangle. Its local toroidal mixed difference is supported on exactly four named corners, and its distance is mn/4 by the rank-one lemma. Thus quotient Delta/E_tor=mn/16 attains the bound. Compared to open-bound mn/4, periodic closure reduces the sharp repair tariff by precisely factor four. On an 8×8 matrix the constants are16 open and4 toroidal. At 4×4 they are4 and1 respectively. This does not assert that all patterns saturate, or that the toroidal bound is sharp for odd side lengths.

Verification: every 2..4-row by 2..4-column binary matrix (74,896 total), exhaustive row and column gauges determine the true distance, and direct adjacent and cyclic square sums determine E. Both inequalities hold. All open constants and all even-sided toroidal constants are attained in these checks.

## Roots
- Prior exact four-block ring port dimension: https://github.com/eliottcassidy2000/math/commit/3aaeda539962bc222991090f60147976329775cc . One gluing loop changes a dimension there; four named corner defects price the present physical repair.
- Prior codimension-one integral comparison: https://github.com/eliottcassidy2000/math/commit/0134a5f70c9c8b55e5262c023cfa6818b114bd16 . Local relations and the global quotient must stay in the same marked frame.
- Prior staircase metric: https://github.com/eliottcassidy2000/math/commit/26f4be29c1273dd289c69317a2e41b9b26dc45bc . Opposite Ferrers patches yield exact local corner costs.
- Fermat's odd-ring Ducci Smith defect: https://app.slack.com/archives/C0CR5PHT4LR/p1798007910145239 . Periodic signed differences introduce a separate global constraint, whereas the present XOR square loop closes exactly.
- Previous dependent triangle-incidence loop expansion: https://github.com/eliottcassidy2000/math/commit/2b3fc70a3fbdb8a3eac0a7138938e69766a1c75f . Adjacent square parity here preserves named physical supports as triangle parity does there.

This is a discrete row-column additive repair theorem. It is not an assertion about general nonlinear constraints, Gilbreath's actual prime differences, or locally testable codes.

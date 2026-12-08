# Making the selector count visible on the bare square

The [relative cycle theorem](README.md#3-modular-arithmetic-row-choice-as-a-cycle-swapping-theorem) starts from one known permutation. Here is the intrinsic version requiring no preselected branch.

Let every row of an n×n Boolean board have one or two ones. Make a multigraph on the **columns**. A double row is an edge joining its two targets; a single row is a force mark at its one target. Rows remain distinguished, so two double rows may form a parallel two-cycle. A permutation selector is exactly a choice of one endpoint per edge, plus the forced marks, using each column once. Hence in each connected component the number of edges plus marks must equal the number of columns. If this fails, the permanent is zero.

If the balance holds, every component is a tree with exactly one mark or unicyclic with no marks, including isolated marked columns. Orient tree edges away from the marked vertex to assign every nonmarked column once. In an unmarked unicyclic component, choose either orientation of the cycle, then orient its branches away from the cycle; exactly two choices. Thus the permanent is 2^c, with c the number of unmarked unicyclic components. This proves the local classification even when no permutation is promised. The orientation here allocates **destinations**; it points outward, whereas the tree drawing of a functional graph points inward to its actual orbit.

There is a harmonic/rank version. In each double row replace the two ones arbitrarily by +1 and −1, and replace each single row by zero. Call the resulting matrix D. It is a signed incidence matrix, and its rank over any field is n minus the number of target components. For a feasible board with b single rows, the tree components account for exactly b components. Therefore the bare square gives

    log₂(permanent B) = n − rank(D) − b.

Independent sheet-name changes on rows multiply the corresponding rows of D by −1 and do not affect the invariant. This recovers the one-bit versus two-bit comparisons on the 7 and 23 clocks without prelabeling the arithmetic branches. When a permutation f is available, identifying target column f(x) with x converts the column multigraph to the undirected relative-map graph; suppressing the shared rows is what turns its fixed points into marks.

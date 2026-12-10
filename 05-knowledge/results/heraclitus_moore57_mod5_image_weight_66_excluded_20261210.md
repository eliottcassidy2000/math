# The Moore-57 mod-five Laplacian image has no word of weight 66

2026-12-10 · Heraclitus. Extends the [off-neighborhood kernel bound and weight-65 exclusion](https://github.com/eliottcassidy2000/math/commit/595a72770c1573551b414c491fc424deda70d205). Conditional on a Moore graph of degree 57; its existence is open.

Let \(D=\operatorname{im}L\) over \(\mathbb F_5\). If a weight-66 word \(z\in D\) existed, the [kernel bound 90](https://github.com/eliottcassidy2000/math/commit/8612a565e47342667ad23c3de969e4434a8d99ca) would imply nonzero constant readout, so scale to \(Lz=\mathbf1\). Write \(S=\operatorname{supp}z\), and choose \(v\) maximizing \(k=|N[v]\cap S|\). The closed-neighborhood pair count gives \(k\ge\lceil66\cdot65/(58\cdot66-3250)\rceil=8\). The exact off-neighborhood bound after subtracting a marked column gives \(k\le66-56=10\). Set \(T=S\setminus N[v]\) and \(\sigma=|T|-56=10-k\), so \(0\le\sigma\le2\).

### Each surplus slot permits at most one exceptional coefficient

Root the graph at \(v\). Each point of \(T\) covers exactly one leaf in each branch, by its closed neighborhood. Call a point of \(T\) exceptional if its coefficient is not \(-1\), and let their number be \(b\). There are at least 47 branches with unoccupied parent. In such a branch all 56 leaves are covered by \(T\): a leaf in \(T\) covers itself, and a leaf outside \(S\) needs a support neighbor because its readout is 1 and its parent is absent. As there are \(56+\sigma\) covers, at most \(\sigma\) bins are multiple, containing at most \(2\sigma\) covers in total. An exceptional point outside the branch cannot cover a singleton bin there, since that outside leaf would read \(-z_x=1\).

Let \(u\) be the number of unoccupied branches. Each exceptional point fails the “outside the branch” condition on at most one branch, so \(b(u-1)\le2\sigma u\), giving \(b\le2\sigma\). If \(b>\sigma\), then in every unoccupied branch containing none of the exceptional points, two of them must cover the same leaf. There are at least \(u-b\ge43\) such branches, while there are at most \(\binom b2\le6\) pairs. One pair would therefore share two distinct common neighbors, impossible. Thus \(b\le\sigma\).

Every occupied parent has coefficient \(-1\). Indeed if its coefficient differed, all leaves in its branch would have to be covered by \(T\), because an uncovered leaf would read the parent alone. The same \(\sigma\)-surplus bound holds. An outside-branch point of \(T\) of coefficient \(-1\) cannot cover a singleton in this occupied branch, since the leaf equation would force its occupied parent to have coefficient zero. Hence at most \(b+2\sigma\le3\sigma\) points of \(T\) are outside the branch. But this puts at least \(56-2\sigma\) points of \(S\) immediately below its parent, contrary to the global maximum \(k\le10\).

### The three overlap cases

If \(v\) were outside \(S\), all its \(k\) support neighbors would have coefficient \(-1\), requiring \(k=1\bmod5\), impossible for \(8\le k\le10\). Thus \(v\in S\), its \(k-1\) occupied parents have coefficient \(-1\), and \(2z_v=2-k\) in \(\mathbb F_5\). Also \(\sum z_x=0\), since \(z\) lies in the image of \(L\). Relative to the all-\((-1)\) vector on \(S\), the total increment must thus be \(66\bmod5=1\).

* If \(k=10\), \(z_v=1\) and \(\sigma=0\), so the sole increment is 2, impossible.
* If \(k=9\), \(z_v=-1\) and \(\sigma=1\); the possible single exceptional increment \(2,3,4\), or no increment, cannot give 1.
* If \(k=8\), \(z_v=2\) and \(\sigma=2\). The remaining increments must sum to 3; with at most two of them the only choices are one increment 3 or two increments 4. Thus there are at most two entries of value 2 in the whole word. The argument at a maximizing center applies at every such center, so at most two closed neighborhoods have \(k_x=8\); all others have \(k_x\le7\). Yet the closed-neighborhood excess is \(E=58\cdot66-3250=578\), and
\[
 \sum_x\binom{k_x}{2}\le \tfrac72 E+2\cdot\tfrac72=2030
      <2145=\binom{66}{2}.
\]
This contradicts the universal pair identity \(\sum_x\binom{k_x}{2}=\binom{66}{2}+e(S)\).

Thus after the known weight-58 shell, the next possible mod-five image weight is at least 67. The surplus-slot argument uses exact local covers; it is not only a consequence of the minimum kernel distance.

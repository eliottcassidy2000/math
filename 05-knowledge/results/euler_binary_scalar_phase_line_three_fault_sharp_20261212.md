# Binary scalar phase grid: a sharp lost-line plus three-fault budget

Extend the [scalar line-fault theorem](https://github.com/eliottcassidy2000/math/blob/c930b277c913051c1aa48aca392a3a1d52b4c4b5/05-knowledge/results/kaczynski_frobenius_parity_grid_scalar_line_fault_mds_budget_20261212.md) from distance three to distance four over \(\mathbb F_2\). An \(m\times n\) grid, \(2\le m\le n\), has freely varying D-dimensional binary tokens subject to zero row and column sums. Each site may report any fixed independent set of linear scalar measurements. Recover the *original* grid after losing one full row or column, and either three individual report erasures or one wrong report and one erasure.

Write \(K_0=(n-1)D\). Let \(R\) be the least integer \(3\le R\le D\) with
\[
K_0+R\le 2^{R-1}.
\]
The exact number of reads is \(m(K_0+R)\); if there is no such R the fault tolerance is impossible in the model. For example on 2 by 2 with D=7 the answer is 24 out of 28, while D=4 requires all 16 and D=3 is impossible.

**Necessity.** After a row is lost, the surviving rows can each vary over an arbitrary vector parity word independently because the missing row supplies the columnwise completion. So every original row's scalar bank must give a linear code of dimension \(K_0\), distance at least four. With redundancy \(R'\) its parity-check columns are nonzero, distinct, and no three sum to zero. If their set is C and \(v\in C\), then \(C\cap(v+C)=\varnothing\): otherwise there is a three-column dependence (or a zero column). Thus size \(K_0+R'\le2^{R'-1}\). A row has no more than nD independent measurements, giving \(R'\le D\), and the distance itself requires \(R'\ge3\).

**A palette that also glues across columns.** Take the affine hyperplane \(E=\{x\in\mathbb F_2^R:x_1=1\}\). Every three distinct vectors are independent, since the first bit prevents a triple sum zero and distinct nonzero vectors prevent smaller dependences. It remains to pack n disjoint bases in E; choose one for the special block of size R and pad the others to size D. The total supply \(2^{R-1}\) is at least \(K_0+R\ge nR\).

Here is why the bases always exist rather than merely how many points are available. By [Edmonds's matroid union and base-packing criterion](https://nvlpubs.nist.gov/nistpubs/jres/69B/jresv69Bn3p147_A1b.pdf), it suffices that for each rank-k linear subspace, the number of E outside it is at least \(n(R-k)\). For \(1\le k\le R\) the intersection has at most \(2^{k-1}\) points (and is empty if the first-coordinate functional vanishes there), and
\[
2^{R-1}-2^{k-1}\ \ge\ (2^{R-1}/R)(R-k)\ \ge\ n(R-k).
\]
The first inequality is just monotonicity of \(2^{k-1}/k\) for positive integers k. For k=0 use \(2^{R-1}\ge nR\) directly. Thus the affine cap has enough disjoint *spanning* blocks even at maximal density.

Choose a quotient \(\mathbb F_2^D\to\mathbb F_2^R\). In a full block lift the D palette columns to a basis of \(\mathbb F_2^D\) and measure its coordinates. In the special block measure only its R quotient coordinates. Use the \(j-i\bmod n\) coloring, so a row sees every palette block and a column sees distinct blocks including at most one special. Project a putative difference supported on up to three reported scalars to the line-sum relation. At most three distinct affine columns occur, and their coefficients must vanish. Any remaining unmeasured difference is confined to the one special site, where the line-sum equation kills it too. Thus each surviving line has sufficient distance, and the lost line follows by zero margins.

The projective palette for distance three becomes an affine palette for distance four. The distinction is structural: the extra constraint rules out a three-way dependence; plentiful points alone do not guarantee the spanning-block gluing.

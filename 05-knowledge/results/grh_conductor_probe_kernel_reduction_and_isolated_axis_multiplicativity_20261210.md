# Protective conductor probes descend to the kernels and double exactly on isolated axes

2026-12-10. Follows the [conflict graph classification](grh_all_axis_minimal_conductor_cube_conflict_graph_20261210.md) and [Gauss's exact 16-tap certificate for \(455\)](https://github.com/eliottcassidy2000/math/commit/863ad7f4fda9b95e2f82ed0985915981b3f82b65). As throughout this lane, protective means against every nonzero vector of nonnegative integer multiplicities, not assertions on actual zero-sharing.

**1. Exact reduction to the product of final kernels.** Let \(K=\prod_i K_i\) be the product of the final unit reduction kernels inside the full residue group \(G=\prod_iG_i\). For any protective exact-conductor probe \(w\) on \(G\), its restriction to the identity fibre \(K\) is already protective. It still has the zero final-fibre sums, hence exact conductor. For every character \(\psi=(\psi_i)\) on \(K\) with all \(\psi_i\ne1\), character extension and orthogonality give
\[
 \sum_{\substack{\chi\in\widehat G\\\chi|_K=\psi}}\widehat w(\chi)
   =[G:K]\,\widehat{w|_K}(\psi).
\]
All the extensions on the left are primitive. A nonnegative integer cancellation of the restricted multipliers would lift, using the same multiplicity on every extension of each \(\psi\), to one for \(w\). Conversely any protective array on \(K\) extended by zero off \(K\) is protective on \(G\), since the full multiplier then depends only on the restriction and aggregation of nonnegative multiplicities preserves being nonzero. Thus the minimum depends only on the list of final kernel orders, in **all** support ranges. Any optimally supported array is already wholly in the identity fibre, since dropping any nonidentity fibre preserves protection.

**2. Marginal lower bound with a multiplicative support cost.** Let \(m(I)\) be the optimum on the axes in \(I\). If \(A\) is a subset of the axes \(I\), then
\[
 m(I)\ \ge\ 2^{|I\setminus A|}m(A).
\]
Indeed set every axis in \(I\setminus A\) to the identity coordinate of the array. The resulting slice on \(A\) is protective: averaging the full Fourier table over the omitted primitive characters keeps exactly this slice up to the product of the group orders, since the imprimitive terms already vanish. For each residual site \(x\) in this protective slice, the full slice with \(A\) fixed at \(x\) is a nonzero exact-conductor array on the remaining axes. Zero fibre sums give at least \(2^{|I\setminus A|}\) entries in it. These supports are disjoint as \(x\) varies.

**3. Exact equality on adjoining isolated axes.** If every added axis is isolated in the effective cyclotomic conflict graph (coprime to every old effective order and to every other added one), then equality holds. On the old board take an optimal protective integer probe and choose its global sign so all primitive normalized Galois traces are positive; this is possible because protection is equivalent to the traces having one strict sign, by taking Galois orbits as multiplicity vectors. On each added axis use the generator difference with strictly positive trace. The effective fields of the added factors and of the old product are linearly disjoint, so the normalized trace of the tensor multiplier factors and is positive. The upper cost is exactly \(2^{|I\setminus A|}m(A)\).

For example attach any \(k\) distinct separate prime powers \(\ell^a\), \(a\ge2\), with \(\ell\notin\{2,3,5,7,13\}\), to the \(455\) core. The resulting conductor requires exactly \(16\cdot2^k\) marks. The same exact doubling conclusion holds on attaching a dyadic axis of exponent at least two (its effective cyclotomic order is one). And the \(12\)-tap odd-leaf star \((30;3,5)\) stays exactly \(12\) when the exponents of the 3- and 5-parts are increased, since those final kernels do not change. Thus the finite base-board constants generate whole infinite exact families.

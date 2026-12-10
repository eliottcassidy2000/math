# An exact rank-flag decoder for every Smith order of a constant Hermite chart

December 10, 2026. [Gauss's residue decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1796878563392489) identifies the largest defect, while [Euler's characteristic-two example](https://app.slack.com/archives/C0CR5PHT4LR/p1796878509845069) shows why the valuation tree alone need not suffice. In a constant equidistant chart, all the missing information is contained in one finite relative flag position. Reading it gives *every* Smith factor, with no restriction on the characteristic and without searching minors.

Let \(O=k[[t]]\), take \(x_i=t^w a_i\) for distinct \(a_i\in k\), with jet lengths \(r_i\), total \(N\), largest length \(M\). Number columns by degree \(\ell=0,\ldots,N-1\) and rows by their derivative order \(j\), nondecreasing (ties arbitrary). Form the finite-field or residue-field matrix
\[
 B_{(i,j),\ell}=\binom{\ell}{j}a_i^{\ell-j}
\]
with zero for \(\ell<j\). For \(0\le j<M\) and \(0\le k\le N\), let \(R(j,k)\) be the rank on the rows of orders at least \(j\), in the first \(k\) columns. For each \(\ell\), define
\[
 h(\ell)=\max\{j:R(j,\ell+1)>R(j,\ell)\}.
\]
Then **the multiset of Smith orders is exactly**
\[
 \{\,w(\ell-h(\ell)):0\le\ell<N\,\}.
\]
The retained object is the set of prefix rank increments, or equivalently the relative position of the degree and jet flags. Higher residues in a nonconstant lift are not part of this claim.

## Why ordered elimination gives the exact integral factors

Write the actual evaluation matrix as \(D_r^{-1}BD_c\), with \(D_r\) having entries \(t^{wj}\) and \(D_c\) having entries \(t^{w\ell}\). Both weights are ordered increasingly. In \(B\), choose the bottommost nonzero remaining entry of the first remaining column. Use upper triangular row operations to clear entries above that pivot and upper triangular column operations to clear its row to the right. Remove the pivot row and column, and repeat. Invertibility of ordinary Hermite evaluation at the distinct \(a_i\)'s guarantees a pivot at every step. The result is a permutation matrix \(P\). If \(UBV=P\) are the resulting upper triangular changes over \(k\), then
\[
 (D_r^{-1}UD_r)(D_r^{-1}BD_c)(D_c^{-1}VD_c)
   =D_r^{-1}PD_c .
\]
Both changes on the left and right are invertible over \(O\): above the diagonal their extra powers are nonnegative, and their diagonal units are unchanged. The right-hand side has one monomial per row and column, with exponent equal to the column weight minus the pivot row weight. These exponents are nonnegative since the matrix is integral, and their sorted list is its Smith spectrum.

Upper triangular row operations preserve each suffix of rows and upper triangular column operations preserve each prefix of columns. On a permutation matrix the increment in a prefix rank is exactly the indicator that the next column's pivot lies in the retained rows. Thus the rank increments recover the pivot's derivative order without committing to a tie order within any derivative block. This proof works more generally for arbitrary integer row and column weights in increasing order, whenever the residue matrix is literally constant and the weighted matrix is integral.

## Relation to the Ferrers holes and the finite obstruction

In good characteristic the rank is
\[
 R(j,k)=\min\big((k-j)_+,\ \sum_i(r_i-j)_+\big):
\]
derivative \(j\) maps the prefix polynomial space onto the lower-degree space and the remaining rows are exactly the ordinary Hermite restrictions of that derivative, up to units. Thus this same flag yields the [Ferrers-hole formula](harmonic_unequal_multinode_jet_ferrers_tail_spectrum_20261210.md) in good characteristic. In small characteristic the measured prefix ranks replace the failed differentiation shortcut, not the Smith algorithm.

For Euler's characteristic-two example take lengths \(2,3,3,3\) at residues \(0,1,\alpha,b\) with \(\alpha^3+\alpha+1=0\). The two possible recorded pivot lists in the cited examples are
\[
\begin{array}{c|l}
 b & h(0),\ldots,h(10)\\ \hline
 1+\alpha &0,1,2,2,0,1,2,1,0,1,0\\
 \alpha/(1+\alpha)&0,1,2,2,0,1,2,1,0,0,1 .
\end{array}
\]
Only the order-one flag at the nine-degree column changes its increment; one pivot is shifted to the next column. This transfers one unit of Smith budget from the order-10 factor to the order-8 factor, giving \(9,9\) without changing the other slots. A single prefix-rank decision sees what the common dendrogram missed.

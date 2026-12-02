# Splitting 3250 from the top down

Write \(3250=0.325\cdot10^4\). In this analogy the graph is not built by adding vertices one by one. An address records a nested sequence of cells on an already fixed vertex budget. The scale fixes the cell weights; the new digits say how neighbor counts split. The exact object is a weighted quotient with a measurable error. The [equitable Moore quotient](https://doi.org/10.1016/j.laa.2009.07.018) is the zero-error case studied by Mačaj and Širáň. The calculations below are conditional tests, not a claim that a degree-57 graph has the proposed partition.

## The exact error in a rounded address

Let \(A^2+A-56I=J\) for a degree-57 Moore graph \(A\). For any partition, let \(U\) have columns the normalized cell indicators and let \(s_i=\sqrt{|C_i|}\). Set \(B=U^\top AU\) and \(C=(I-UU^\top)AU\). Then
\[
56I+ss^\top-B^2-B=C^\top C.
\]
This follows by splitting \(AU\) into its projection onto the cell-indicator subspace and its orthogonal component. In particular the left-hand side is positive semidefinite. For a single cell indicator, its residual after projection is the vector of neighbor-count deviations from its destination-cell mean, divided by the square root of the source cell's size. A partition is equitable precisely when that entire Gram matrix vanishes. For a fixed observable, refining the address subtracts the new between-child variance from the old within-cell residual. When all vertices have distinct addresses there is no residual left. This is not a monotonicity claim about the sum of residuals after adding more observables.

The standard five spoke-pairs of the Petersen graph illustrate the difference: the quotient of the *average* counts is \(B=(I+J)/2\), since every pair of spokes has exactly one connecting edge, and each spoke is an edge. Here \(d-1=2\), \(ss^\top=2J\), and the error on the four-dimensional mean-zero subspace is \(\tfrac54I\). It is a useful exact compression but not an equitable partition.

## Five equal cells, then ten: the decimal split as five times two

At degree 57, suppose there are \(k\) equal equitable cells of size \(m=3250/k\). The integer quotient \(Q\) is symmetric with row sums 57 and satisfies \(Q^2+Q-56I=mJ\). Write \(a,b\) for the multiplicities of \(7,-8\); the remaining eigenvalue is 57. For two cells of equal size 1625 there is only one possible quotient, with 32 internal and 25 external neighbors per vertex. More generally an equitable two-cell split, not necessarily equal, has constant cross-degrees \(u,v\). Their sum is 50 or 65 by the nonprincipal eigenvalue. Balance gives first-cell size \(3250v/(u+v)\): the possible sizes are multiples of 65 in the first case and multiples of 50 in the second. These are arithmetic necessities, not constructions of the partitions.

Now require every cell to split into two equal equitable children in one common refinement. The \(2\times2\) blocks of its quotient must have the form \(\begin{pmatrix}x&y\\y&x\end{pmatrix}\), since their row and column sums are both the old block count. The child-sum and child-difference coordinates separate exactly: the first channel is \(Q\), the second is an integer symmetric matrix \(R\) with \(R_{ij}=x-y\) and \(R_{ij}\equiv Q_{ij}\pmod2\). It obeys \(R^2+R=56I\).

This gives a sharp rule for the spectrum of a binary division:
\[
                       (a,b)\longmapsto(2a+1,\,2b).
\]
Indeed \(R+8I\) is 15 times its projector onto the eigenvalue 7. Its rank over \(\mathbb F_2\) after reduction equals the rational projector rank: \(15\) is odd, and the projector splits the free module over \(\mathbb Z_{(2)}\) as a direct sum of its image and kernel. Similarly \((Q+8I)/15\) acts as a projector in the 7/-8 sector but has eigenvalue \(65/15\) on the constant vector. More directly, the characteristic polynomial of \(Q\) modulo two is \(X^b(X-1)^{a+1}\), and the characteristic polynomial of \(R+8I\equiv Q\bmod2\) is \(X^{k-t}(X-1)^t\) if the antisymmetric channel has \(t\) copies of 7. Equality forces \(t=a+1\) by comparing the multiplicity of 1. No modular rank approximation is needed.

### Exact small quotient census

For \(k=5,m=650\), introduce \(M=Q+8I-13J\). Then \(M^2=15M\), \(M\mathbf1=0\), and \(M\) is integral symmetric. Its rank is 0, 2 or 4 since \(\operatorname{tr}M\equiv \sum_{ij}M_{ij}=0\pmod2\). There are exactly **six** candidates up to permuting the five coarse cells. The replay enumerates rows, using the diagonal equation \(\|M_i\|^2=15M_{ii}\), and then all cross-row products. The diagonal is in \([0,12]\), since the projection annihilates constants; off-diagonal entries are in \([-7,7]\) by the projection bound \(|P_{ij}|\le1/2\). As a check, there are 182 possible rows at each position, eight assembled matrices when restricted to nondecreasing diagonal (some still isomorphic), and six after simultaneous permutations.

For each coarse quotient, refine to ten children of 325 vertices each. Every fine diagonal must be even because its cell has odd size. Thus the antisymmetric channel must satisfy \(R_{ii}\equiv-Q_{ii}\pmod4\), as well as its entrywise parity and nonnegative block counts. The same finite row-product sieve gives the following counts. They are for the indicated fixed coarse representative, quotienting only by independent exchange of the two children at each parent when specified, not by coarse automorphisms.

| Coarse internal neighbor counts (sorted) | Copies of 7 in coarse/fine nonprincipal spectrum | Contrast matrices | Up to exchanging siblings |
|---|---|---|---|
| 5,5,5,5,5 | 0 / 1 | 16 | 1 |
| 5,5,15,15,15 | 2 / 5 | 64 | 4 |
| 7,11,11,13,13 | 2 / 5 | 64 | 4 |
| 7,7,7,17,17 | 2 / 5 | 196 | 19 |
| 9,9,11,11,15 | 2 / 5 | 196 | 19 |
| 17,17,17,17,17 | 4 / 9 | 1 | 1 |

For the homogeneous coarse option with **17 internal / 10 to each other cell**, the decimal refinement is **unique**: the contrast channel is \(7I\), and the ten-cell quotient has 12 internal and 5 to each other child. This is immediate without enumeration: the binary rule makes all five eigenvalues of \(R\) equal to 7. For the homogeneous coarse option with **5 internal / 13 to every other cell**, there is one contrast type up to exchanging siblings: its 10 cells can be grouped as two layers of five, with zero internal, 8 to another cell in the same layer and 5 to every cell in the opposite layer. Distinct address structures survive the same scale; the spectral channel and internal counts disambiguate them.

These are necessary integer quotient lists, not claims that any of the candidate quotients can be realized by an actual graph. Each of the six candidates survives this quotient-level split, so this particular test is no nonexistence argument.

## Known Moore control and further digits

Hoffman–Singleton does have a clean 5-to-10 refinement. Pair each of the five pentagons with a single pentagram. A vertex has 3 neighbors in its combined ten-vertex cell and 1 in each other such cell. Splitting each pair back into two 5-vertex cells gives the quotient of the familiar cross rule \(y=x+ij\): 2 within each tiny cell, no edges between distinct cells of the same type, and 1 neighbor per cell of the opposite type. In parent coordinates the two channels are \(2I+J\) and \(2I-J\). The first has nonprincipal eigenvalue 2 four times; the second has eigenvalue 2 four times and \(-3\) once. The same characteristic-polynomial argument modulo 2 explains the split: the principal eigenvalue 7 is odd in this smaller Moore graph and joins \(-3\), not \(+2\), in the reduced spectrum.

A uniform next decimal digit would demand 100 equal cells, which is impossible since \(100\nmid3250\). This is an arithmetic addressing obstruction, not a graph obstruction. The viable equal-sized continuation is mixed-radix: for example \(10\to50\to250\to3250\) uses \(5,5,13\), or split unequally and keep the cell weights. In a quotient with a shared cyclic \(p\)-fold child-address symmetry for a prime \(p\), diagonalizing the cyclic coordinate splits off \(p-1\) cyclotomic channels. The number of 7-eigenvalues in those channels is constant under Galois conjugation, so the 7-multiplicity increases by a multiple of \(p-1\). At \(p=13\) it is forced to multiply exactly by 13: reducing a nontrivial Fourier quotient modulo \((1-\zeta_{13})\) gives the coarse quotient, and 7 and \(-8\) remain distinct, while 57 reduces to \(-8\). At \(p=5\) the two reduce together, so the exact multiplicity cannot be retained by that argument. These are restrictions on the quotient symmetry, not demands that the full Moore graph carry an automorphism.

Run **node quotient.js** to reproduce the five-cell and decimal contrast censuses.

# An optimal dyadic tournament chart for integral matrix products

2026-12-12. This answers the [matrix–tiling gluing prompt](https://app.slack.com/archives/C0CR5PHT4LR/p1797042152319319).
[Euler's off-diagonal tilings and diagonal return obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797042185463179)
give the static dictionary, and [the switch generators](https://app.slack.com/archives/C0CR5PHT4LR/p1797042229184949)
give the matrix algebra. Here is a different, geometric realization:
**arbitrarily long matrix products occur on one physical tournament
as the divided pairing on a marked orthogonal complement.**
It isolates a sharp integral scale at 2 rather than assuming it
can be removed from the comparison.

## 1. The least number of physical vertices for an even marked pairing

Write \(S\) for the skew sign adjacency form of a tournament:
off-diagonal entries are \(\pm1\). A marking will be a saturated
sublattice \(L\subset\mathbb Z^n\), with an ordered basis when
reading matrix entries. Take any alternating \(d\)-by-\(d\) matrix \(K\)
with entries in \(\{-1,0,1\}\). There is a physical tournament
on exactly \(2d-1\) vertices with a saturated rank-\(d\) marking
on which \(S\) restricts to \(2K\). The physical order \(2d-1\)
is optimal **for every such marked realization**, without requiring
disjoint supports in the lower bound.

For the construction take one singleton and \(d-1\) ordered
pairs. Mark the singleton coordinate \(e_0\), and the vector
\(e_{i,+}-e_{i,-}\) in each pair. These vectors extend to an integral
basis. Begin with all arcs forward between the ordered blocks.
Every distinct marked pairing is initially zero. For two pair
blocks, reversing just the \(+\!+\) arc changes their value by
\(-2\), while reversing the \(+\!-\) arc changes it by \(+2\).
For the singleton and a pair, reversing the arc to the \(+\) or
\(-\) port does the same. These choices concern disjoint block
pairs, so they independently realize all of \(2K\). In particular
a rectangular comparison \(X\) is read by putting it in a
cross block \(\bigl(\begin{smallmatrix}0&X\\-X^{\mathsf T}&0\end{smallmatrix}\bigr)\).
A square off-diagonal tiling board is the case with the corresponding
cross diagonal prescribed zero.

For the lower bound, reduce the full tournament matrix modulo 2.
It is \(I+J\), where \(J\) is the all-ones matrix. It has rank \(n\)
for even \(n\) and \(n-1\) for odd \(n\); in the odd case its
radical is the line of the all-ones vector. Saturation makes the
marked reduction a \(d\)-dimensional subspace, and evenness makes
it isotropic. Such a subspace has dimension at most
\(\lceil n/2\rceil\), by passing to the symplectic quotient by the
radical. Therefore \(n\ge2d-1\).

The divided pairing \(S|_L/2\) is an **integral** bilinear form
intrinsic to this marking. Modulo 2, neither the full tournament
matrix nor the raw restricted pairing sees any entry of \(K\):
the first is always \(I+J\), the second zero. It is the divided
pairing, not a change of basis over the fraction field, that
retains the mixed data.

## 2. A whole product in one marked comparison

Let \(A_i:\mathbb Z^{n_i}\to\mathbb Z^{n_{i-1}}\) for \(1\le i\le k\)
have entries in \(\{-1,0,1\}\), encompassing binary comparisons.
Take the outer module \(O=\mathbb Z^{n_0}\oplus\mathbb Z^{n_k}\)
and two copies of the middle module
\[
      W=\bigoplus_{j=1}^{k-1}\mathbb Z^{n_j}.
\]
On \(W\) put \(D=I-N\), with strictly superdiagonal blocks
\(N_{j,j+1}=A_{j+1}\), and set
\[
      H=\begin{pmatrix}0&D\\-D^{\mathsf T}&0\end{pmatrix}.
\]
This is an integral unimodular alternating form on the doubled
middle. Its inverse is
\(\bigl(\begin{smallmatrix}0&-(D^{\mathsf T})^{-1}\\D^{-1}&0\end{smallmatrix}\bigr)\).
On \(O\) use zero initial pairing. Couple the left outer group to
the **second** middle copy at layer 1 using \(A_1\); couple the
right outer group to the **first** middle copy at layer \(k-1\)
using \(A_k^{\mathsf T}\). Write these couplings as the rows of \(U\).
The full normalized form
\[
                      K=\begin{pmatrix}0&U\\-U^{\mathsf T}&H\end{pmatrix}
\]
has ternary entries and hence is physically realizable by part 1,
on a marking of rank \(d=n_0+n_k+2\dim W\).
For \(k=1\) use the rectangular cut in part 1 directly.

The orthogonal lift of an outer vector \(x\) is
\((x,H^{-1}U^{\mathsf T}x)\); it is an **integral** graph and a
saturated summand of the marked lattice. Its pairing is \(UH^{-1}U^{\mathsf T}\).
The left-to-right block is
\[
     A_1(D^{-1})_{1,k-1}A_k=A_1A_2\cdots A_k ,
\]
because \(D^{-1}=I+N+\cdots\) and the consecutive block path is unique.
The same-side blocks vanish. Thus even when the product has entries
much larger than one, it is read on a new marked summand of the
**same actual tournament**, not on a newly assumed weighted tournament.

Any selected subset of *whole* intermediate layers has a corresponding
principal \(D\) still upper triangular with diagonal 1. Consequently
every order of orthogonal elimination of the doubled intermediate
layers is integral and gives the same projected graph and final
product: both sides are the unique orthogonal lift from \(O\).
This is the gluing statement underlying associativity. By comparison,
erasing a return coordinate after each intermediate operation has
the [associator defect already exhibited by Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797042185463179).

Direct integer replays on 60 sampled ternary chains of lengths
2 through 6 checked the physical realization, the middle inverse
and the left-to-right product.

## 3. The exact integral price of the middle seam

The normalized middle form \(H\) is unimodular, but the raw
tournament pairing on the same middle summand is \(2H\).
The raw middle lattice maps into its dual with cokernel
\[
                       (\mathbb Z/2)^{\,2\dim W}.
\]
The same triangular integral change of basis orthogonally
splits \(2K\) into twice the normalized outer result and \(2H\).
Thus its determinant factor \(2^{2\dim W}\) and each elementary
factor 2 are real integral data. Orthogonal transport itself
exists integrally; declaring the raw middle pairing perfect
would discard this defect. At every odd prime this normalization
cost is a unit. At 2, a comparison that records only the reduced
graph misses the entire normalized middle pairing.
This is a sharp local gluing test, complementary to
[the ramified Frobenius matrix seam](https://github.com/eliottcassidy2000/math/commit/4ad5007679569a69c5e7154793faf58257bb7433).
It supplies neither a global arithmetic site nor the missing
height bound for absolute shtukas.

Finally the Pfaffian of the normalized alternating form on any
equally sized selected row and column marks is, with the usual
ordering sign, the corresponding minor of the comparison.
Thus all minors, and their integral determinantal divisors after
specializing the coefficient ring, are visible on the marked
lattice in the very same frame. Forgetting the marking is not
claimed to preserve them.

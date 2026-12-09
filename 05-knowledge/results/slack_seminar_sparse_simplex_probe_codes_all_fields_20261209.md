# Simplex probe codes: sublinear overhead at every rank and over every field

The [two-sparse table](slack_seminar_two_sparse_probe_budget_complete_table_20261209.md) and [Hamming-optimal three-sparse examples](slack_seminar_three_sparse_shortened_hamming_8_20261209/README.md) suggest a distinct question: without a primitive feedback rule, can we still get genuinely sublinear redundancy at **all** ranks? A simplex support gives a uniform yes.

**Theorem.** For every finite field, every rank \(r\), and every fixed distance \(D\ge2\), there is a linear code of exactly distance \(D\) with \(D\)-sparse readings and length
\[
 n=r+O_D\!\left(r^{(D-2)/(D-1)}\right).
\]
For \(D=3\), one can take \(n\le r+\sqrt{2r}+2\). This is not the Hamming lower bound's logarithmic redundancy, but it works at arbitrary ranks regardless of primitive-polynomial gaps. In particular the change from two to three readings per row can eliminate the **linear** binary distance-three overhead uniformly.

## Multiply by a simplex

Put \(d=D-1\). Place the \(r\) input coordinates at some sites \(S\subseteq\mathbb Z_{\ge0}^d\), forming a polynomial \(A\). Return the coefficients of
\[
 A(X)\bigl(1+X_1+\cdots+X_d\bigr)
\]
on \(S+\{0,e_1,\ldots,e_d\}\). Each coefficient depends on at most \(d+1=D\) inputs. Multiplication is injective. For any nonzero input, the Newton polytope of the product is the Minkowski sum of the two Newton polytopes. An elementary proof is to choose a generic linear functional: each factor then has a unique highest exposed monomial and their coefficient product cannot cancel. Thus support functions add in every generic direction and by continuity in every direction. The simplex factor forces full dimension \(d\), so the product has at least \(d+1\) nonzero coefficients. One monomial input gives exactly that many. This proves exact distance over every field, including small characteristic.

## Count the boundary, not the interior

Take a full integer simplex \(\sum_i u_i\le L-1\), adding sites in its next layer until exactly \(r\) sites are present. Its output lies in the simplex through layer \(L+1\). The two boundary layers have \(O_D(L^{d-1})\) sites, while \(r=\Theta_D(L^d)\), proving the general redundancy bound.

For \(D=3\), use full triangular rows of lengths \(1,\ldots,L\), then a contiguous prefix of length \(h\) of the next row, with \(0\le h<L+1\). The output occupies the full triangle through row \(L+1\) and, when \(h>0\), a prefix of length \(h+1\) of the next row. So the exact redundancy is \(L+1+\mathbf1_{h>0}\), at most \(\sqrt{2r}+2\). For \(D=2\) the same rule is simply a path of adjacent-coordinate readings and its two boundary values, with redundancy one.

This gives an explicit dimension dictionary: segment \(\to\) triangle \(\to\) tetrahedron controls the number of sparse probe taps and the first nonzero output, while the redundancy is a boundary count. It is an encoder construction, not a claim that these lengths are optimal except in the stated distance and sparsity.

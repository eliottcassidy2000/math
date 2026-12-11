# Sparse prime locks admit unequal, unbounded noise budgets

Generalize [Shannon's bounded-noise lock](https://github.com/eliottcassidy2000/math/commit/6a1f4ce5fa4f9539636df6732b4a23efea4f2e0c).
On selected distinct prime decks, suppose the principal transport
coordinates have exact orders \(p^{j_i}\), with \(p\) odd. Identify
the cyclic selected transport coordinates with
\(C_i=\mathbb Z/p^{j_i}\) using the principal part of \(b=-2\).
Allow independent noise of order at most \(p^{h_i}\), with different
\(h_i\) at each coordinate. Keep the Teichmüller part on the separate
prime-\(p\) coordinate and all unused decks unrestricted. Let
\(e_i=(j_i-h_i)_+\) be the **effective depth**.

The actual locked group \(D\) on the selected coordinates consists
of tuples \(x_i\) whose residues mod \(p^{e_i}\) come from one common
\(a\in\mathbb Z_p\). The sequence \(e_i\) need not be increasing.
A single finite read bank \(I\) recovers the principal unit mod
\(p^m\), for \(m>\beta=v_p(b^{p-1}-1)\), exactly when
\[
 \max_{i\in I}e_i\ \ge\ m-\beta .
\]
On the full squarefree norm module there is a rank-one continuous
quotient retaining this locked deck when \(\sup_i e_i=\infty\).
When \(\sup_i e_i<\infty\) there is **no nonzero finite-dimensional
continuous \(p\)-adic quotient** retaining this locked deck.

Indeed the independent-noise subgroup \(U\) is the product of the
subgroups killed by reduction mod \(p^{e_i}\). The quotient \(D/U\)
is the diagonal image of \(\mathbb Z_p\) in the product of those
effective residue groups. It is \(\mathbb Z_p\) in the unbounded
case, and \(\mathbb Z/p^{\sup_i e_i}\) otherwise. The same calculation
on a finite bank determines the common exponent only mod
\(p^{\max_{i\in I} e_i}\); by LTE, \(b_{\mathrm{principal}}^a\bmod p^m\)
needs the exponent mod \(p^{m-\beta}\), proving sharpness.
If the effective depths are unbounded, this quotient supplies the
continuous exponent and hence the character taking \(b\) to \(b\).
Euler's coset-function construction then gives the rank-one quotient
of the completed group-ring module.

In the bounded case, a finite dimensional continuous \(p\)-adic
representation of the retained deck has finite image on \(U\) and
on the unrestricted coordinates. Each such group has dense torsion,
and a sufficiently small open subgroup of the compact matrix
image is torsion-free, so a compact image with dense torsion must
be finite. The remaining quotient is finite, hence the image of
\(b\) would have finite order. It cannot act as the scalar \(-2\)
on a nonzero \(p\)-adic vector space. Thus arbitrarily large ambient
clock orders do not suffice when the noise eats all but a bounded
number of effective digits. Conversely one can let the restored
noise grow without bound, even as \(h_i=j_i-o(j_i)\), provided the
unconsumed depths are unbounded.

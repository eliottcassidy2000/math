# Two gluing operations give opposite denominator laws

In the [disjoint joint-read example](https://github.com/eliottcassidy2000/math/commit/de5b721132cf4eb13dc8f05a18252abe09de68e8/05-knowledge/results/nemenyi_joint_ternary_tetrahedra_exact_denominator_20261211.md), two ternary tetrahedral banks have denominator 9 individually and 81 when one combines their lossy reads. In a shared read with the outside coordinates retained, the correct operation instead forces a common divisor. The distinction is not disjoint versus intersecting by itself; it is whether the other input is read **lossily or exactly**.

## Pair two lossy reads: Smith invariants multiply

For independent carrier lattices \(V_1,V_2\) with read sublattices \(L_i\subseteq V_i\), the rows obtained by pairing one read from each bank span \(L_1\otimes_{\mathbb Z}L_2\) inside \(V_1\otimes_{\mathbb Z}V_2\). Smith bases for the individual inclusions diagonalize the combined inclusion: the nonzero diagonal entries are all products \(d_{1i}d_{2j}\). The rational image rank is the product of the image ranks, and if both images have positive rank the torsion exponent is the product of their exponents (the largest Smith entries). This gives the factor \(9\cdot9\) without any geometric shared direction.

## Glue with exact outside labels: tensor the quotients over the seam

Let two state spaces of translations have a shared subgroup \(S\), with independent complements: \(G_i=S\oplus A_i\) and \(G=S\oplus A_1\oplus A_2\). Write \(R=\mathbb Z[S]\), \(R_i=\mathbb Z[G_i]\), and \(I_i\subset R_i\) for the translation-invariant local read ideal (a bank of all affine-fibre rows is such an ideal). Lift each local row **at every fixed value** of the missing outside address. Its ideal on \(G\) is then the ordinary extension of \(I_i\), not a product with the other bank's norm. Consequently the global unread quotient is exactly
\[
 \frac{\mathbb Z[G]}{I_1\mathbb Z[G]+I_2\mathbb Z[G]}
   \cong (R_1/I_1)\otimes_R(R_2/I_2).
\]
This follows by the quotient universal property and the equality \(\mathbb Z[G]=R_1\otimes_R R_2\). In particular, if both local banks recover rationally and their torsion exponents are \(e_1,e_2\), the glued bank is killed by \(\gcd(e_1,e_2)\), since either scalar already annihilates its own factor. If just one is rationally complete, its exponent alone still kills the glued quotient.

More generally let \(u_i(\chi)\) count the local unread characters on \(G_i\) restricting to character \(\chi\) on \(S\). After complex diagonalization, tensoring over \(R\) can pair only equal seam characters. The exact global free rank is therefore
\[
 \sum_{\chi\in\widehat S} u_1(\chi)u_2(\chi).
\]
Neither total unread count determines this dot product. This is the precise marking needed to transport rationally invisible directions through an exact seam. It is not a Smith-exponent formula when both local banks retain rational channels.

For example take two independent ternary tetrahedral banks with the same local quotient \(\mathbb Z/9\oplus(\mathbb Z/3)^3\). If their reads are paired lossily, the exponent is 81. If each local read is made at a fixed full label of the opposite side, the quotient tensor over \(\mathbb Z\) is \(\mathbb Z/9\oplus(\mathbb Z/3)^{15}\), of exponent only 9. Sharing a further address can reduce it more by the seam relation; it cannot recreate the lost factor of nine without changing the read operation.

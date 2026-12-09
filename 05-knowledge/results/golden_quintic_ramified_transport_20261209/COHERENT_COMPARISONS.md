# A commuting Frobenius-comparison system, with exact modification lengths

The glued polygon does more than fail a strict endomorphism test. It supplies an explicit comparison that is an isomorphism away from the indicated prime, and satisfies the full composition law where that comparison is generically invertible.

On B_l let Psi_n(x)=D_n(x) for positive n, as in the invariant cyclotomic model. Let v=e_1 in the free rank-two module. Define the matrix
\[
 P_n(x)=[\,v,\ (A(x)^n-D_n(x)I)v\,].
\]
Cayley–Hamilton of A^n gives
\[
 A(x)^n P_n(x)=P_n(x) A(D_n(x)).
\]
The first column is the fixed marked vector. The second is forced among intertwiners with that first column, because the first column of A(D_n(x)) is (D_n(x),1)^t. Consequently
\[
 P_{mn}(x)=P_n(x)P_m(D_n(x))=P_m(x)P_n(D_m(x)).
\]
One can also see this by applying the previous intertwining identity to v. Thus independently ordered comparisons agree as **matrices**, not just as traces or on their split fibers.

The determinant of P_n is C_n(x), the second-kind polynomial, from the lower coordinate of A^n v. If (n,l)=1 its two normalized values are n and
\[
 \frac{\zeta_l^n-\zeta_l^{-n}}{\zeta_l-\zeta_l^{-1}},
\]
a unit in the real cyclotomic integers: the ratio is a root of unity times a ratio of cyclotomic associates since n is coprime to l. The values match modulo l. By eliminating the upper-right entry using the first unit pivot, the cokernel of P_n is B_l/(C_n). The augmentation gives an exact identification with Z/n: if the rational reading is divisible by n, division by n on that branch and by the cyclotomic unit on the other branch preserves the shared residue, since n is invertible there. In particular for every prime p≠l this is a comparison perfectly invertible off p, with a **single length-one modification at p**. The basis using the marked vector cannot avoid this length; indeed even unmarked conjugacy fails mod p on the rational branch, where A(2)^p=I but A(2)≠I. For n with multiple prime factors the modifications compose by the exact monoid law above, not an independent selection of different local frames.

At n=l, P_l has determinant f_l(x), zero on the entire golden branch in characteristic zero. There is no prime-supported vector-bundle isomorphism repair for this same lap operator: the two generic Jordan types already differ. That identifies exactly which comparison cannot be copied to the ramified prime while leaving the coefficient object unchanged.

This is a concrete prime-local, coherent comparison system over a single integral base, in the same spirit as a shtuka modification but for this two-dimensional model and away from its conductor. It does not extend Scholze's absolute-shtuka formalism or give cohomological positivity. The open construction problem now has a specific target: include the marked ramified extension (and hence its conductor kernel) while recovering this exact unramified composition law, rather than replacing the model by independent scalar Frobenius eigenvalues.

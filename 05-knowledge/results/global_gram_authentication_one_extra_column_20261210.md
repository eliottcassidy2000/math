# One extra Gram column glues local basis certificates over the integers

The [finite local Gram certificate](https://github.com/eliottcassidy2000/math/commit/9396092c4dc6f9c2df3ab41d39c2b1793fd3d553) and Euler's self-authenticating square sample work prime by prime. A random square integer frame, however, is a basis at all primes with density zero. One more column changes that density to a positive uniform constant. Its **mixed Gram entries** are precisely what lets the prime-varying basis selections glue into one integral form.

Let \(A\) be a nonsingular symmetric integral \(r\times r\) matrix. Pick an integral \(r\times m\) frame \(X\), \(m\ge r\), and retain only its full matrix \(G=X^TAX\) and the expected discriminant \(\Delta=|\det A|\). Write \(D_r(M)\) for the gcd of all \(r\)-rowed minors of \(M\), with 0 if all vanish. Then
\[
 D_r(G)=\Delta\,D_r(X)^2.
\]
Indeed, for any column sets \(I,J\) of size \(r\), the mixed minor \(G_{I,J}\) is \(X_I^TAX_J\), whose determinant is \(\det A\,\det X_I\,\det X_J\). The gcd of all pairwise products is the square of the gcd, including signs and zero products.

Thus \(G\) authenticates itself by the exact integer test \(D_r(G)=\Delta\); equivalently there is an invertible \(r\)-column chart at each prime, possibly a different chart each time. The test is simultaneously a verification and a construction: it says \(X:\mathbb Z^m\to\mathbb Z^r\) is onto by Smith form. The integral kernel of the retained \(G\) is then the kernel of \(X\), since \(X^T\) is injective and \(A\) nonsingular. Take a basis of the quotient \(\mathbb Z^m/\ker G\), computed from \(G\) alone by integral Smith or Hermite reduction. The induced form in that basis is integrally congruent to \(A\). Equivalently \(G\) is integrally congruent to \(A\oplus0_{m-r}\). This uses one common mixed board, not an assertion that separately specified local isometry classes identify a global lattice.

## The single extra column and its rate

For \(m=r+1\), let \(c\) be the vector of signed maximal minors of \(X\). Then the ordinary adjugate is \(\operatorname{adj}G=(\det A)cc^T\). The primitive radial direction of \(G\) is \(c/\gcd(c)\) up to sign, read from any nonzero column of the adjugate by dividing out its gcd. Under acceptance this is \(c\) itself. Choose a Bézout row \(y^T\) with \(y^Tc=1\); then \(\ker y^T\) is an explicit integral complement to the null direction. Restrict \(G\) to a basis there. This is a direct single-overlap gluing construction. For example \(X=(2,3)\) has no single globally invertible column. Nevertheless its Gram matrix is \(A\) times \(\left(\begin{smallmatrix}4&6\\6&9\end{smallmatrix}\right)\), and the column combination \((-1,1)\) recovers \(A\) in one step.

For \(m=r+s\), \(s\ge1\), the natural density of acceptance in large integer boxes is
\[
   \prod_p\prod_{j=s+1}^{s+r}(1-p^{-j})
    =\prod_{j=s+1}^{s+r}\zeta(j)^{-1}
\]
by the [rectangular unimodular density theorem](https://arxiv.org/abs/1803.08785) of Micheli and Weger. At each prime the factors come from completing independent rows over \(\mathbb F_p\); the theorem supplies the required large-prime tail for the integer-box limit. At \(s=0\), even the density upper bound from finitely many primes tends to zero by the \(j=1\) factor. Thus **one spare column is minimal for positive limiting sampling density**, and with one spare the lower bound \(\prod_{j\ge2}\zeta(j)^{-1}\) is greater than \(0.435\), uniformly in the rank. Local Gram precision and global redundancy pay distinct costs: a prime's worst Smith exponent governs its finite precision, while adding one column changes the all-prime sampling product from divergent obstruction to positive density.

If \(A\) has a saturated radical, pass first to its free integral quotient, of rank \(r\), with its induced nonsingular form. In the same proof \(\Delta\) is the gcd of the nonzero maximal minors of the original matrix and \(X\) means the projections of the sampled columns to the quotient. Nondegenerate information and null directions are not conflated.

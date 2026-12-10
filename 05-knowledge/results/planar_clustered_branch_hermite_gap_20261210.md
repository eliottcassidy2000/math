# Colliding planar directions separate free and fixed parameters by an exact Hermite gap

**PROVED**, integral formal local geometry. The [transverse full branch-bank theorem](planar_unparameterized_full_branch_bank_straightening_20261210.md) could prescribe all normal values at no extra cost after matching the radial profile. The [pinned-rank census](planar_pinned_mixed_characteristic_exact_rank_census_20261210.md) likewise has a full normal register when reductions are distinct. When the slopes meet modulo \(p\), normal repair can cost strictly more than the radial test, even at a weight prime to \(p\), with no mixed-characteristic torsion needed.

Let \(\mathcal O\) be a \(p\)-adic DVR, \(r\ge2\), \(p>2r\), and let \(d\ne0\) belong to the maximal ideal. Mark the two axes and the \(r\) lines with slopes \(t_i=t+d u_i\), where \(t\) is a unit and the \(u_i\in\mathcal O\) have pairwise distinct residues. Let \(N\ge2r+1\) be prime to \(p\). The profiles are perturbations in degree \(N-1\) of the form \(y=t_i x+c_i x^{N-1}\).

- The image of free-parameter straightening for the leading jet by maps flat in lower nonlinear weights has elementary divisors \(1,d,\ldots,d^{r-1}\), up to units.
- The fixed-\(x\) image has elementary divisors \(1,d^{r+1},d^{r+2},\ldots,d^{2r-1}\). It is the exact fixed-\(x\) coefficient test at weight \(N\) for full profiles, regardless of lower weights.
- There exist full branch banks admitting an exact unparameterized straightening but admitting no fixed-\(x\) one. Therefore the parameter-preserving conclusion of the transverse result does not carry over to this cluster.

These are image lattices over \(\mathcal O\), not the pinned-rank count over a finite quotient with only congruence conditions on the normal data.

## 1. Converting the radial and normal tests to polynomials

Use mixed coordinates \(y=z+A(x,z)\), \(X=x+B(x,z)\), \(Y=z\). The determinant-one condition is the closedness of \(A\,dx+B\,dz\); preservation of the two axes as sets imposes \(A(x,0)=B(0,z)=0\). At weight \(N\) define the radial polynomial
\[
 C(w)=A(1,w)+w B(1,w).
\]
Closedness and homogeneity give \(C'(w)=N B(1,w)\): in differentiating, replace \(\partial_zA\) by \(\partial_xB=(N-1)B-w\partial_zB\) on \(x=1\). Since \(N\) is a unit, \(C\) ranges over all polynomials of degree at most \(N-1\) with \(C(0)=0\), via the potential \(x^N C(z/x)/N\). None of its terms are pure. The free leading shift is \(C(t_i)=c_i\), since on the target line \(z=t_i X\) the source discrepancy \(y-t_i x\) equals \(A+t_iB\) to leading order. For the exact fixed-\(x\) profile the desired restrictions are \(A(x,t_i x)=g_i(x)-t_i x\), \(B(x,t_i x)=0\). They are degreewise linear even for arbitrary profiles, and add \(C'(t_i)=0\) in the given weight.

For the free test write \(C(w)=w S(w)\) and divide each output row by the unit \(t_i\). Reduce \(S\) modulo \(\prod_i(w-t_i)\) and expand the remainder in powers of \(w-t\); the evaluation matrix is the unit Vandermonde on the \(u_i\) times \(\operatorname{diag}(1,d,\ldots,d^{r-1})\).

## 2. Fixed-\(x\) costs

Reduce \(C\) modulo the monic \(\prod_i(w-t_i)^2\). This does not change its values or first derivatives at the \(t_i\), and gives a remainder \(H\) of degree at most \(2r-1\). Conversely every such \(H\) can be repaired to \(C(0)=0\) by adding a constant multiple of that squared product, since its value at 0 is a unit and \(2r\le N-1\). Thus there is no pure-axis condition left in the small Hermite problem.

The exact equations \(H'(t_i)=0\) imply
\[
 H'(w)=\prod_{i=1}^{r}(w-t_i)\sum_{j=0}^{r-2}s_j(w-t)^j.
\]
Indeed the monic linear factors divide successively, using that \(\mathcal O\) is a domain and the \(t_i\) are distinct. Conversely these are all possible derivatives: every primitive in degree at most \(2r-1\) can be divided by its degree over \(\mathcal O\). Set \(P(u)=\prod_i(u-u_i)\). Subtract the first output value from each of the other rows. Integration and \(w=t+du\) give
\[
 H(t_i)-H(t_1)=\sum_{j=0}^{r-2}
       d^{r+j+1}s_j\int_{u_1}^{u_i} P(u)u^j\,du,\qquad 2\le i\le r.
\]
The moment matrix in this equation is invertible modulo the maximal ideal. A vector in its kernel would give a polynomial of degree at most \(2r-1\), normalized to vanish at \(u_1\), with value and first derivative both zero at each of the \(r\) distinct reductions. Such a polynomial has at least \(2r\) roots counted with multiplicity and must be zero; its derivative then forces the vector to vanish. This gives the claimed elementary divisors; the first value is freely adjustable by a constant in \(H\). In particular when *all* nonlinear coefficients of a target profile are supported in weights \(N\ge2r+1\) prime to \(p\), these exact lattices characterize full fixed-\(x\) straightening: prescribe the closed mixed form separately in each occupied degree and use zero forms elsewhere.

## 3. Two concrete obstructions

An explicit full unparameterized witness is the mixed potential \(x^{N-1}z/N\). It yields
\[
 X=x+x^{N-1}/N,\quad Y=z,\quad
 y=z(1+(N-1)x^{N-2}/N).
\]
Pulling back the exact lines \(Y=t_i X\) gives a bank with leading coefficient \(c_i=t_i\). Its pairwise differences have ideal \(d\mathcal O\), whereas an exact fixed-\(x\) map would force all differences into \(d^{r+1}\mathcal O\). This is a full example, not just a leading-jet mismatch for one proposed map.

The higher-bank obstruction is also genuinely joint. At \(r=3,p=7,d=7\), with \(u=(0,1,2)\) and \(t=1\), the moment rows are \((1/4,7/60)\) and \((0,-4/15)\), with determinant \(-1/15\), a unit. A monomial perturbation with coefficient vector \((0,0,7^3)\) at weight \(N=8\) passes the exact fixed-\(x\) test for every pair of extra lines (each pair costs only \(d^3\)); it fails the all-three test because \(7^4\) must divide every output difference. The two axes are kept in each test.

**Next test:** determine the joint Hermite/radial image for clusters with several pairwise distance scales, or at \(p\mid N\), where division by \(N\) meets the relative digit obstruction. This result does not assert a full classification of unparameterized banks in the colliding regime, a finite-quotient census, or a polynomial Jacobian statement.

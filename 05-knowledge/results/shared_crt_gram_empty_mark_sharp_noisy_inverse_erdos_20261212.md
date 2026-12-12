# Which extra eigenvalue makes the shared-CRT Gram inverse stable?

**Proved, sharp.** Given the old symmetric shared-gate spectrum and just the **largest** eigenvalue after adding an empty mark, the unlabelled occupancy has a uniform inverse error bound
\[
  \|p^\uparrow-q^\uparrow\|_\infty\ll_D
       \Delta^{1/\max(2,D-1)}.
\]
Here \(\Delta\) is the maximum error across the ordered old eigenvalues and this one new eigenvalue, using the divided Gram normalization. The exponent cannot improve, even in finite rational CRT charts. By contrast the **smallest** newly read eigenvalue gives at best exponent \(1/D\). Thus the two scalar reads are equally sufficient in exact arithmetic, but for \(D\ge3\) they are not equally informative under noise. This concerns the arithmetic covariance chart, not a resolution of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

[Nemenyi independently proved the sharp exponent for the top read, including noise in both spectra](https://github.com/eliottcassidy2000/math/commit/6502fee23ba1a692cec0fd196739644248164cab), and [Littlewood independently analyzed its spread and padding dependence with the old spectrum exact](https://github.com/eliottcassidy2000/math/commit/5b19feb233ffa55ec6d3afa8ba1c7378735657d2). The comparison with the bottom read is the additional distinction here.

## 1. Polynomial form and the benefit of the top read

Let \(D\ge2\), \(p\) a probability vector on \(D\) marks, \(v_i=\sqrt{p_i}\), and \(P_p(x)=\prod_i(x-p_i)\). Use the matrices \(\operatorname{diag}(p)-vv^\top/D\) and \(\operatorname{diag}(p)-vv^\top/(D+1)\) on the old positions, the latter the restriction of the padded board. [Kaczynski](https://github.com/eliottcassidy2000/math/commit/313eb200bb8a4c1a6c27c1812a45484aa031ebf5) and [Shannon](https://github.com/eliottcassidy2000/math/commit/8a69663a414f60e509c9045233a3fe9d36c14078) give the characteristic polynomials \(xP'_p(x)/D\) and \(F_p(x)=(P_p(x)+xP'_p(x))/(D+1)\). Remove one structural zero from the old spectrum, retaining the \(D-1\) ordered roots of \(P'_p\), including any extra zeros. Let \(\lambda_p\) be the largest root of \(F_p\), and likewise for \(q\).

Put \(c=1/D\) and \(R=\max_i\{|p_i-c|,|q_i-c|\}\). If \(R=0\) the vectors agree. All critical points and \(\lambda_p,\lambda_q\) lie in \([c-R,c+R]\): use Rolle for the critical points and rank-one interlacing for the largest padded eigenvalue. On the complex disk \(|x-c|\le2R\), factor the derivatives into their critical points to get
\[
  |P'_p(x)-P'_q(x)|\ll_D \Delta R^{D-2},
  \qquad |F'_p(x)|\ll_D R^{D-2}.
\]
The first estimate is a telescoping difference of \(D-1\) factors. The second follows from \(F'_p=(2P'_p+xP''_p)/(D+1)\), using \(R\le1\). In particular
\[
  |P_p(\lambda_q)-P_q(\lambda_q)|
   \le (D+1)|F_p(\lambda_q)-F_p(\lambda_p)|
           +|\lambda_q|\,|P'_p(\lambda_q)-P'_q(\lambda_q)|
   \ll_D \Delta R^{D-2}.
\]
Integrate the derivative-difference bound from this point to any point of the disk. Thus throughout the disk \(|P_p-P_q|\ll_D\Delta R^{D-2}\). The gain over a coefficientwise bound is the factor \(R^{D-2}\); the largest padded read stays at the **occupied scale**, even when all occupancies nearly coincide.

## 2. Match the roots without losing the gain

Change variables \(x=c+Rz\) and divide the polynomials by \(R^D\). Their roots lie in \([-1,1]\) and the difference on \(|z|\le2\) is at most \(\eta=C_D\Delta/R^2\). Swap \(p,q\) if necessary so that the reference normalized vector has a root of absolute value 1. Its roots sum to zero, so two roots are at distance at least 1.

Here is the matching estimate. For \(\eta\) small take the union of radius-\(\rho\) disks around the reference roots, with \(\rho=C'_D\eta^{1/(D-1)}<1\). Choose the radius slightly larger if necessary to avoid tangent circles. On its boundary every factor of the reference polynomial has magnitude at least \(\rho\), and at least one has magnitude at least \(1/2\) by the separation of two roots. Thus the modulus is at least \(\rho^{D-1}/2>\eta\). Rouché on each component matches root counts (or use the straight polynomial homotopy, which cannot have a zero crossing a component boundary). The components have diameter at most \(2D\rho\), and at the real endpoints this bounds the distance of the sorted roots. For larger \(\eta\) use the trivial bound 2. In the original coordinates,
\[
 \|p^\uparrow-q^\uparrow\|_\infty
      \ll_D R\min\left(1,(\Delta/R^2)^{1/(D-1)}\right).
\]
If \(\Delta\ge R^2\) this is \(O_D(\sqrt\Delta)\). Otherwise for \(D\ge3\) it is \(O_D(\Delta^{1/(D-1)}R^{(D-3)/(D-1)})\), and for \(D=2\) it is \(O(\Delta/R)\le O(\sqrt\Delta)\). This proves the advertised uniform estimate, including competing errors in the old spectrum and the new scalar. It is not necessary to estimate the hidden constant first using an unscaled coefficient norm.

## 3. Optimality and a bad choice of extra eigenvalue

For \(D\ge3\) write \(m=D-1\). Fix \(0<a<b<1\) with \(ma+b=1\), and distinct real \(s_1,\ldots,s_m\) with sum zero. For small \(\epsilon>0\), let
\[
 P_\epsilon(x)=(x-b)\prod_{i=1}^m(x-a-\epsilon s_i).
\]
Compare \(P_\epsilon\) to \(P_\epsilon+\kappa\epsilon^m\), with fixed nonzero sufficiently small \(\kappa\). The original spectra coincide exactly. Under \(x=a+\epsilon y\) the second cluster polynomial divided by \(\epsilon^m\) converges to \((a-b)\prod_i(y-s_i)+\kappa\). This has \(m\) distinct real roots and no root equal to an original \(s_i\) when \(\kappa\ne0\); the root near \(b\) stays real and simple. By persistence across disjoint small sign-changing intervals all roots are real, positive and sum to one. At least one sorted occupancy changes by \(\asymp \epsilon\).

At \(\epsilon=0\), the largest padded eigenvalue is simple and strictly above \(a\). For example the two-dimensional block of the rank-one perturbation on the uniform cluster vector and the \(b\)-coordinate has a negative characteristic value at \(a\), and every remaining direction has eigenvalue \(a\). Thus the perturbation by \(\kappa\epsilon^m/(D+1)\) in \(F_p\) moves its top root by \(\asymp\epsilon^m\), by the simple-root estimate. The uniform exponent cannot exceed \(1/(D-1)\). For \(D=2\), the old spectrum is constant and the top padded eigenvalue for \(p=(1/2-\epsilon,1/2+\epsilon)\) is \(1/3+\sqrt{1+12\epsilon^2}/6\). Comparing to \(\epsilon=0\) gives an error of order \(\epsilon^2\), so exponent \(1/2\) is sharp.

Now instead read the **smallest** padded eigenvalue, taking positive occupancies throughout. Choose two distinct positive isospectral profiles by a small vertical shift of a simple-rooted occupancy polynomial (for \(D=2\) any two distinct profiles suffice). Affinely shrink both profiles toward the uniform vector by factor \(\epsilon\). Their old spectra still coincide, as their derivative polynomials are affinely conjugated. Their roots differ by order \(\epsilon\), their polynomials by a constant of order \(\epsilon^D\). At uniform occupancy the bottom padded eigenvalue is \(c/(D+1)\), isolated and simple, so the two smallest padded eigenvalues differ only by order \(\epsilon^D\). This proves the sharp obstruction to a better exponent using that choice. The exponent \(1/D\) is attainable: the old spectra control the nonconstant coefficients Lipschitzly; the root equation at the padded read controls the constant Lipschitzly; then the disk matching proof uses the elementary lower bound \(\rho^D\) without any separation assumption. This estimate holds for any consistently identified padded scalar obeying the root equation, even at a collision; for the numerical bottom read one may keep the restriction to old positions so it is defined at zero.

Both sharpness families can be approximated by rational occupancies to error smaller than the displayed spectral scales, so the same uniform lower bounds hold for rational physical charts. This preserves the spectral error orders: the spectra are those of the orthogonal compressions \(\Pi\operatorname{diag}(p)\Pi\) and \(\Pi_+\operatorname{diag}(p,0)\Pi_+\), with \(\Pi\) and \(\Pi_+\) projection onto the coordinate-sum-zero spaces. Equality of the nonzero spectra follows from the two Gram factorizations, and the ordered spectra of the compressions vary Lipschitzly with the occupancies. Shannon's padded-CRT construction realizes each rational approximation by distinct rows at the respective moduli. We do not assert exact rational isospectral deformations in all dimensions.

## Archive lenses

- March's [Cayley–Delannoy confidence and sensitivity experiment](https://github.com/eliottcassidy2000/math/commit/007a69a6971ae50f8c312a422ad8ac5b3fe00545) separated a summary read from its reliability. Here two equally exact scalar inverses have different sharp noisy exponents.
- July's [far-element perturbation lemma](https://github.com/eliottcassidy2000/math/commit/9bdf30d74900846808e1e7976d6a98ee8ab21dd5) suggested isolating one separately controlled factor. In the normalized root disks a separated root removes one small factor from the stability cost.
- November's [marked Moore-grid spectral constraints](https://github.com/eliottcassidy2000/math/commit/ae0d132096177ab33dbee9021b654ba6b76f30d8) distinguish a marked reference extension from the unmarked spectrum. Here the added empty mark is the reference extension, and we compare its observable choices rather than changing the old occupancy data.

The arithmetic use is to budget uncertainty in a compressed shared-residue covariance read before composing it with other charts. The argument does not bound the remaining overlapping rows in an arbitrary activated congruence family.

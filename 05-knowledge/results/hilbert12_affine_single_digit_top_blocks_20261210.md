# Full-order affine phases from every single-digit orbit

[The projective moment argument](https://github.com/eliottcassidy2000/math/commit/6a0bb3b897e4c198aa9cda742fc1ae6ae6593426) gives a short necessity proof for the \(q/p+2\) threshold, identifies the sole surviving point-moment orbit at equality, and realizes all its lower-digit candidates. [Kaczynski's integral convolution proof](https://github.com/eliottcassidy2000/math/commit/247a13f3cf85a3e01f306937097fb82f8c944d1a) shows all \(k\) of them lift for every placement, so the bound is sharp.

Here is an extension of the integral correction to additional blocks. Put an omitted direction at infinity, let \(U\) be the finite omitted slopes, \(t\) the tested count, and work over the unramified coefficient ring of residue \(\mathbb F_q\) as in the convolution proof. For multiplicative-character exponent \(1\le j\le q-2\), put \(D=q-1-j\) and
\[
 \mathcal P_j=\operatorname{span}_{\mathbb F_q}\{x^u:0\le u<D,\ u\le_p D\}.
\]
The mod-\(p\) image of the complementary convolution \(K_D*z\) on the sum-zero domain is exactly \(\mathcal P_j\). Indeed the coefficient of \(x^u\) is a scalar times moment number \(D-u\), nonzero precisely at the indicated Lucas positions. All these moments and the zeroth are independent. The leading coefficient vanishes because the zeroth moment is zero.

If \(\mathcal P_j\to\mathbb F_q^U\) by evaluation is surjective, the block gives exactly \(\dim\mathcal P_j-|U|\) top Smith factors over the unramified extension. The integral evaluation operator then has a unit minor, permitting a correction in \(p\mathcal O\) to make an arbitrary permitted mod-\(p\) polynomial vanish exactly on \(U\). The complementary character identity turns the corrected vector into a normalized relation modulo \(q\); the same identity shows every normalized relation has this form. This sufficient test does not decide rank-deficient sparse evaluation sets.

Take the rotated orbit of the single-digit exponent \(j=a p^{k-1}\), \(1\le a\le p-1\), excluding an exponent outside \(1,\ldots,q-2\). All lower digits of \(D\) are \(p-1\), so \(\mathcal P_j\) is the full interval of degrees below \(D\). At \(|U|\le D\) interpolation gives the surjectivity; at \(|U|\ge D\) the root bound gives no top factor. Frobenius transports the same count to all \(k\) blocks in the orbit. Therefore this orbit contributes exactly
\[
             k\max(0,t-a q/p-1)
\]
full-order factors whenever at least one direction is omitted. At \(a=1\) this is the threshold contribution; for larger \(a\) it certifies further geometry-independent summands, without claiming that multi-digit orbits cannot contribute there. At effective phase orders lower than \(q\) this is a statement about the full integral Smith group, not about an imaginary-quadratic unit group of magnitude \(q\).

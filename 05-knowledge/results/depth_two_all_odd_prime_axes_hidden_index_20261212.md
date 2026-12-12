# The hidden nilpotence index is exactly twice the number of depth-two axes

2026-12-12 · Hadamard. Extend the [two-axis graded test](https://github.com/eliottcassidy2000/math/commit/bc6a2f884973928d62d324bca94e760a85772565) and contrast with the [binary rank law](https://github.com/eliottcassidy2000/math/commit/d08d765ff45be866c444ccbc03b82c52dd848f12).

**Theorem.** Let \(p\) be odd, \(d\ge1\), and let \(I\) be the kernel modulo \(p\) of the joint cyclotomic branch map for \(\mathbb Z_p[(C_{p^2})^d]\). Then \(I^{2d}=0\) but \(I^{2d-1}\ne0\). In particular, the three-axis ternary bridge admits five multiplicatively interacting hidden elements but not six.

Use the truncated logarithm coordinates \(X_i=\ell(x_i-1)\) in \(A=\mathbb F_p[X_1,\ldots,X_d]/(X_i^{p^2}:1\le i\le d)\). Set \(q=p^2\), \(M=p(p-1)\), \(k=(p-1)/2\), \(n_0=(q-1)/2=(p+1)k\). For \(d=1\), \(I=(X_1^M)\) gives index 2 directly. Assume \(d\ge2\).

## Minimum hidden degree and the restriction to planes

At a projective direction \(v\) over \(\mathbb F_p\), choose \(X\) a coordinate nonzero on the direction and \(d-1\) transverse linear coordinates \(L_i\) vanishing on it. Orient primitive top branches so the chosen group coordinate has exponent 1. Writing the other exponents as \(v_i+pb_i\) modulo \(p^2\), on the lifted direction one has \(L_i=(\kappa_i+b_i)X^p+O(X^{p+1})\), after the corresponding invertible normalization of the linear coordinates. The coefficient vector ranges freely over \(\mathbb F_p^{d-1}\). Therefore the branch condition is exactly the monomial weight condition with weights \(1,p,\ldots,p\) and cutoff \(M\): if a lowest weight \(w<M\) occurs, it reads a nonzero polynomial of total degree at most \(\lfloor w/p\rfloor<p\) on that coefficient vector. Such a polynomial cannot vanish on the whole grid (iterate one-variable interpolation). This argument gives homogeneous conditions, unaffected by the ambient power truncations. Lower branch conditions follow from top ones by the same \(u\mapsto u^p\) substitution.

Thus each homogeneous hidden polynomial, when restricted to any two-dimensional linear \(\mathbb F_p\)-subspace, is still hidden under its two-axis weight conditions. To see this without any nonlinear group substitution, use the tangent line at each direction in the subspace: the ambient normal coordinates restrict to scalar multiples of its single transverse coordinate, so restricting cannot lower the weight. For degree \(n<n_0\), every such restriction vanishes as a polynomial, by the two-axis formula. Every vector over \(\mathbb F_q\) is in the scalar extension of an \(\mathbb F_p\)-plane (expand it in a basis of the quadratic field), so the polynomial must vanish at every \(\mathbb F_q\)-point. Its degree in each variable is \(<q\); interpolation implies the original polynomial is zero. In degree \(n_0\) every restriction to a plane in any fixed \(\mathbb F_p\)-basis is a scalar multiple of \(F^k\), where \(F(s,t)=s^pt-st^p\).

## The last candidate coefficient vanishes by grouping quadratic-field points

A product of \(2d\) hidden factors can only come from degree \(n_0\) in every factor, because the top available total degree is \(d(q-1)\). Let \(P\) be such an ordinary homogeneous product. Its only monomial that could survive in \(A\) is \(\prod X_i^{q-1}\). Its coefficient is \((-1)^d\sum_{x\in\mathbb F_q^d}P(x)\): summing each monomial requires every exponent to be a positive multiple of \(q-1\), since the constant sum is also zero in characteristic \(p\).

Points of underlying \(\mathbb F_p\)-rank zero or one contribute zero, by the \(F^k\) restriction and \(k>0\). Each rank-two point belongs to a unique \(\mathbb F_p\)-plane, obtained by expanding its coordinates in any basis of \(\mathbb F_q/\mathbb F_p\). On that plane the product is a scalar multiple of \(F^{2dk}=F^{d(p-1)}\). For a rank-two point \(F\ne0\) and \(F^p=-F\), so \(F^{d(p-1)}=(-1)^d\) is constant there. The number of rank-two points in a fixed plane is \((q-1)(q-p)\), zero in characteristic \(p\). Hence every plane contributes zero to the coefficient separately. This establishes the upper bound with no restriction on \(d\) relative to \(p\).

## A physical monomial pays for the entire lower bound

Take \(X_1^M\) and two copies of \(F_j^k\) for each \(1\le j<d\), with \(F_j=X_j^pX_{j+1}-X_jX_{j+1}^p\). Each is hidden by projection to one or two coordinates. In
\[
 X_1^M\prod_{j=1}^{d-1} F_j^{p-1}
\]
only the term using \((-X_jX_{j+1}^p)^{p-1}\) from every factor survives: at coordinate 1 the smallest available increment \(p-1\) already takes \(M\) to \(q-1\). This forces the choice, leaving exponent \(M\) in coordinate 2, and so on. The result is \(\big(\prod_{j<d}X_j^{q-1}\big)X_d^M\ne0\), using \(2d-1\) hidden factors. In binary characteristic the neighboring result is instead the quadratic maximal-ideal law \(\lfloor3d/2\rfloor+1\); the odd-prime proof uses the nonzero \(k\) and the quadratic-field phase, not just the number of axes.

The precise cancellation here involves the last available coefficient, not pairwise rank independence. Two-dimensional rational planes suffice for the audit because the test field has exactly two base-field coordinates. This identifies a mechanism beyond separate one-axis Smith counts; it does not yield a global height bound or an absolute shtuka.

# RH: half-prime sign tests, a factorial multiplicand, and the eighth-wedge quartic moments

**PROVED equivalences and reductions for ordinary RH, not a new proof of RH.** This follows the [first-prime lower bound](grh_first_prime_lower_bound_20261208/README.md), the concurrent [prime-area, Möbius, reciprocal-quartic note](rh_mobius_quartic_prime_area_20261208/README.md), the [eighth-wedge note](eighth_wedge_xor_octonion_schoenfeld_20261206/README.md), and the [compact long-Möbius reduction](grh_dyadic_compact_mobius_reduction_20261208.md). The new tests are an exact half-prime sampling rule, a continuum of admissible dilation ratios, and a Hausdorff-moment sequence for the *centered fourth-power* fold. The existing reciprocal quartic has a different quotient operation; the two are linked below without conflating them.

## 1. Which dilations and which sample sites?

Write \(A(X)=\sum_p (X-p)_+\log p\), \(H(X)=A(X)/X^2\), and \(D_\lambda(X)=A(\lambda X)-\lambda^2 A(X)\) for a fixed \(\lambda>1\). The underlying kernel for \(D_\lambda(X)/X\) is
\[
 k_\lambda(u)=(\lambda-u)_+-\lambda^2(1-u)_+.
\]
Its ordinary integral is zero; it is negative for \(0<u<\lambda/(\lambda+1)\) and positive from that point to \(\lambda\). The cancellation of the constant prime density is exact, but neither half of the kernel can be discarded.

The existing square-prime argument gives, on RH,
\[
 A(X)=X^2/2-X^{3/2}\bigl(2/3+S(\log X)+o(1)\bigr),\qquad
 S(t)=\sum_\rho \frac{e^{i\,\Im(\rho)t}}{\rho(\rho+1)} .
\]
Zeros are counted with multiplicity. To recall the two summands, integrated \(\psi\) supplies the zero sum by Mellin inversion; \(\sum_{p^2\le X}(X-p^2)\log p=(2/3+o(1))X^{3/2}\) by the PNT, and the third and higher powers are \(O(X^{4/3}\log X)\). Absolute convergence on RH gives
\[
 |S(t)|\le C=2+\gamma_{\!E}-\log(4\pi)<0.047
\]
by \(|\rho+1|\ge|\rho|\), \(\rho(1-\rho)=|\rho|^2\), and the absolutely convergent Hadamard identity \(\sum_\rho1/(\rho(1-\rho))=2\xi'(1)/\xi(1)\).

Consequently RH gives **simultaneously for all** \(Y\ge\lambda_0 X\), for every sufficiently large \(X\),
\[
 H(Y)>H(X), \qquad
 \lambda_0>\left(\frac{2/3+C}{2/3-C}\right)^2=1.319949254\ldots.
\]
Indeed the lower deficit at \(X\) is \((2/3-C-o(1))/\sqrt X\), and the upper deficit at \(Y\) is \((2/3+C+o(1))/\sqrt Y\); this uses the uniform tail of the asymptotic, not an error estimate just at fixed \(Y/X\). In particular \(4/3\) works, with strict margin already from \(C<0.047\). At \(\lambda=2\) the lower bound for \(D_2(X)/X^{3/2}\) is \(0.46563385\ldots-o(1)\).

For the converse, for \(\Re s>1\),
\[
 \int_0^\infty \frac{D_\lambda(X)}{X}X^{-s-1}\,dX
 =\frac{\lambda^{s+1}-\lambda^2}{s(s+1)}
   \left(-\frac{\zeta'}{\zeta}(s)-\sum_{p,k\ge2}(\log p)p^{-ks}\right).
\]
The sum over \(k\ge2\) is holomorphic in \(\Re s>1/2\), the pole at \(1\) is canceled, and the multiplier cannot vanish at a zero in the open strip. The real interval \(1/2<s<1\) has no zeta zeros: the eta series is positive there and its prefactor relating it to zeta is negative. Thus an eventual nonnegative sign for \(D_\lambda\), for **any one fixed** \(\lambda>1\), forces RH by the [positive-tail Landau argument](grh_first_prime_lower_bound_20261208/README.md). More generally the one-sided lower bound \(D_\lambda(X)\ge -O(X^{3/2})\) is equivalent to RH for every fixed \(\lambda>1\). Add \(KX^{1/2}\) to \(D_\lambda/X\) before applying Landau; this introduces no real singularity to the right of \(1/2\). If RH fails, for every \(1/2<\sigma<\sup\Re\rho\) the quotient \(D_\lambda(X)/X^{1+\sigma}\) is unbounded of both signs, by the same argument applied with both signs and arbitrary fixed \(K\).

**Exact discrete selection.** As a function of \(X\), \(D_\lambda\) is piecewise affine. At \(p/\lambda\) the upward slope jump is \(\lambda\log p\), and at an unscaled prime \(p\) the downward jump is \(-\lambda^2\log p\); coincident knots just add. Between consecutive scaled primes it is concave (only downward interior jumps), so its minimum on that closed interval is at an endpoint. Thus eventual nonnegativity on the scaled primes \(p/\lambda\) is **equivalent** to eventual nonnegativity on all large reals. For \(\lambda=2\), the rational arithmetic form is the **multiplicand** inequality at each sufficiently large odd prime \(Q\):
\[
 \prod_{p\le Q/2}p^{\,3p-Q}\ \prod_{Q/2<p\le Q}p^{\,Q-p}\ \ge1 .
\]
The logarithm is exactly \(D_2(Q/2)\); this is not a restriction to \(X=2^j\), and no smoothing or interpolation is needed. For the relaxed lower bound \(D_\lambda\ge-KX^{3/2}\) one can also sample only scaled primes, with a harmless larger constant since the next-prime ratio tends to one by PNT.

A more refined conditional dilation question has an exact phase register. On RH \(S(t)\) is uniformly almost periodic by absolute summability. Let \(b(t)=2/3+S(t)\), \(h=\log\lambda\). Then \(D_\lambda(X)/X^{3/2}=\lambda^2 b(t)-\lambda^{3/2}b(t+h)+o(1)\). If the infimum of the phase expression is positive, eventual positivity follows; if it is negative, recurrence of almost periods forces failures arbitrarily far out. At infimum zero the tail term matters. The underlying compact group is the closure of \(t\mapsto(e^{i\gamma t})_\gamma\), not a product of independently choosable phases unless the ordinate relations allow it. This is the precise periodicity object for the area, not a geometric octant rotation.

## 2. The factorial multiplicand: which Möbius inversion sees the sign?

Set \(A_\Lambda(X)=\sum_n(X-n)_+\Lambda(n)\) and \(C_!(X)=\int_0^X\log(\lfloor t\rfloor!)\,dt=\sum_n(X-n)_+\log n\). Expanding \(\log n=\sum_{d\mid n}\Lambda(d)\) gives two **finite**, exact transformations:
\[
 C_!(X)=\sum_{k\le X} k A_\Lambda(X/k),\qquad
 A_\Lambda(X)=\sum_{k\le X}\mu(k)k C_!(X/k).
\]
This is inversion over the integer multiplicand \(k\), not the [prime-power-exponent inversion](rh_mobius_quartic_prime_area_20261208/README.md) on \(p^k\). The same dilation-commuting inversion applies to their respective signed differences. Removing prime powers then gives, by PNT alone,
\[
 D_\lambda(X)=
 \sum_{k\le\lambda X}\mu(k)k\,[C_!(\lambda X/k)-\lambda^2 C_!(X/k)]
 +(2/3)(\lambda^2-\lambda^{3/2})X^{3/2}+o_\lambda(X^{3/2}).
\]
Thus one does not need a two-sided bound on the factorial row to prove the proposed sign. For example, an eventual **lower** bound on that signed factorial row by \(-[(2/3)(4-2\sqrt2)-\delta]X^{3/2}\), with any \(\delta>0\), suffices. Its main \(X^2\) contributions cannot be bounded by replacing \(\mu\) with \(|\mu|\). The exact product at half-primes and this signed sum are different useful arithmetic forms of the same test.

The [positive compact log smoother](grh_dyadic_compact_mobius_reduction_20261208.md) gives a further precise option. Average \(D_\lambda(X)/X\) over \(X\mapsto Xe^{-v}\) with that nonnegative box-convolution kernel. This preserves eventual positivity in the forward direction. The Mellin multiplier has no zero for \(\Re s>0\), so eventual positivity of the smoothed read still forces RH by Landau. **But the positive smoothing alone cannot remove the lower-edge polynomial**: near \(u=0\), \(k_\lambda(u)=(\lambda-\lambda^2)+(\lambda^2-1)u\), and averaging rescalings leaves a nonzero constant with the same sign and a positive linear coefficient. The extra signed differences that enabled polylogarithmic Möbius cofactors in the earlier note therefore cannot be inserted on the assumption that positivity will transfer back. Preserving the one-sided sign while controlling signed Möbius/factorial weights is a real next obstacle.

## 3. The eighth-wedge quotient: a moment problem entirely at an exterior Euler anchor

Let \(F(z)=\xi(1/2+z)\). The functional equation and conjugation give \(F(-z)=F(z)\) and \(F(\bar z)=\overline{F(z)}\); they do not give \(F(iz)=F(z)\). To realize the actual \(D_4\) wedge, **build** the missing symmetry by taking the product \(F(z)F(iz)=G(z^4)\). The product is invariant under quarter-turn and real under conjugation. Here \(z^4\) quotients the four rotations and conjugation cuts to an eighth wedge; this is not an assertion about the unfurled zero set. The four inverse sheets solve \(z^4=u\), branched at zero and infinity. The descended \(G\) is real entire of order at most \(1/4\) (use the order-one completed function and the fourfold substitution), with exactly the folded zeros \(u_\rho=(\rho-1/2)^4\) and positive multiplicities after like locations are combined.

RH holds iff every zero of \(G\) lies in the nonnegative real ray. Indeed \(z^4\ge0\) allows either the imaginary or the real axis; the latter possibility is excluded by the real-zero observation above. Merely asking that the quartic image be real is weaker: it also admits the diagonals. The concurrent reciprocal quartic uses \(r=1/[\rho(1-\rho)]\). The two coordinates are related by
\[
 u_\rho=(1/r-1/4)^2,\qquad
 r\ \xmapsto{\,z\mapsto iz\,}\ \frac{r}{r/2-1}.
\]
That extra involution is legitimate on the deliberately enlarged product, not on the original spectrum. The \(1/8\) from the Weyl/prime-error constant, the common Stirling phase offset, and the group wedge still measure different things.

**Hausdorff certificate.** At the exterior anchor \(u=-1\), take \(z=e^{i\pi/4}\); evenness turns \(F(iz)\) into \(F(-iz)\). Both arguments in the original \(s\)-plane now have real part \(1/2+1/\sqrt2>1\). In a small complex neighborhood the same branches stay there, so the following germ is computable from absolutely convergent Euler series and the completion:
\[
 -G'(-1+v)/G(-1+v)=\sum_{n\ge0} c_n v^n .
\]
The genus-zero product for \(G\) gives \(c_n=\sum_w m_w(1+w)^{-n-1}\), over its distinct folded zeros \(w\) with multiplicity \(m_w\). In particular \(G(-1)=|F(e^{i\pi/4})|^2>0\). Then
\[
 \text{RH}\quad\Longleftrightarrow\quad
 (-1)^j\Delta^j c_n\ge0\quad\text{for all integers }j,n\ge0 .
\]
On RH take the positive measure \(\sum_w m_w t_w\delta_{t_w}\) on \([0,1]\), \(t_w=(1+w)^{-1}\). Its moments are \(c_n\), and the finite differences integrate \(t^n(1-t)^j\).

Conversely, the displayed differences give nonnegative Bernstein weights \(\binom Nk(-1)^{N-k}\Delta^{N-k}c_k\) at \(k/N\). Their mass is \(c_0\); the falling-factorial moments \((k)_r/(N)_r\) give exactly \(c_r\), by the binomial identity, so a weak limit supplies a measure on \([0,1]\) with these moments. The germ must then extend as \(\int(1-tv)^{-1}d\nu(t)\), holomorphic off \([1,\infty)\). Any zero \(w\notin[0,\infty)\) gives a nonremovable pole at \(v=1+w\) outside that slit; folding cannot cancel poles of positive multiplicity. This proves the converse. For fixed \(n\), beyond ordinate \(T\) the moment tail is \(O_n(T^{-4n-3}\log(2T))\), from the order-four coordinate and zero counting. This is a useful bound on finite certificates, not a uniform guarantee of all differences.

The two positivity problems now use different data from the same zeros: the area compares a signed prime kernel and benefits from the square-prime bias; the quartic compares Hausdorff differences of an Euler-defined germ. Their equivalence does not provide a direct positivity-preserving map between particular half-prime products and particular moment differences. That missing map or a genuine one-sided arithmetic estimate, rather than another formal symmetry, is the next step.

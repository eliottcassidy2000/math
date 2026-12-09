# Degree-one prime Pascal rows: a nondilation GRH criterion with an exact escape rate

**PROVED:** For any number field, a single array of finite sums over degree-one rational-prime data tests RH for its Dedekind zeta function. On the critical line the row norm is \(O(N+1+\log D/d)\) with an absolute effective constant. An off-line zero forces exponential growth, at a rate computed below. The theorem does not prove the prime bound unconditionally.

**Inheritance.** The [split-prime sign](grh_split_prime_one_sided_conductor_20261209/README.md) and [compact-filter obstruction](grh_split_prime_one_sided_conductor_20261209/FILTERS.md) fix the target and why a uniformly bounded square offset cannot work there. Use the [reciprocal-quartic Hausdorff fold](rh_prime_area_dilation_hausdorff_20261208.md), but replace full-completion positivity by a Bernstein growth test stable under removal of entire Euler rows. Unlike the [integer Pick test](grh_real_integer_pick_matrices_20261209/README.md), the new input does not use the conductor, gamma terms, or the residue degrees above one. Unlike the [sparse Cayley moments](grh_positive_tournament_moments_prime_only_polynomial_samples_20261208.md), the two jointly weighted readings here are \(t\) and \(1-t\), not just powers of one complex phase. The concurrent [prime-jump energy](rh_prime_jump_energy_outside_dilation_filters_20261209.md) is a separate nondilation proof route for ordinary RH; it uses a local geometric jump and not the present fold. The signed binomial transform comes from [Hausdorff's moment method](https://geodesic.mathdoc.fr/item/MZ_1921__9_167613/); it is applied here without assuming that the first-prime coefficients are moments of a positive measure.

## Arithmetic recipe

Let \(d=[K:\mathbf Q]\), \(D=|\operatorname{disc}K|\), and \(r_K(p)\) count the prime ideals of norm \(p\). Put \(a=9/4\), \(s(z)=1/2+\sqrt{a(1-z)}\) with the principal square root, and for any cutoff \(Y\) define the germ at zero
\[
 F_Y(z)=\frac{a}{2d(s(z)-1/2)}
   \left(\frac1{s(z)-1}
    -\sum_{p\le Y}\frac{r_K(p)\log p}{p^{s(z)}}\right).
\]
In row \(N\), use any cutoff \(Y_N\ge16^N\). For example use the first prime with \(r_K(p)>0\) at or above \(16^N\). For Galois \(K\), excluding finitely many ramified primes, these are just the completely split primes, so \(r_K(p)/d=1\) on this stream. Such knots exist arbitrarily far out: the omitted Euler rows are regular at \(s=1\), so the degree-one series has a pole there. Ramified primes can also be omitted from the finite sums: this adds a finite sum to the error in §3 and changes constants depending on the field, but not exponential detection. The uniform bound stated here uses all degree-one primes.

For \(0\le m\le N\) set
\[
 b_{N,m}(Y)=[z^N](z-1)^{N-m}F_Y(z),\qquad
 L_N(Y)=\sum_{m=0}^N\binom Nm |b_{N,m}(Y)|.
\]
If \(c_j=[z^j]F_Y\), the cell is explicitly \(\sum_{j=0}^{N-m}(-1)^j\binom{N-m}{j}c_{m+j}\). This is finite arithmetic at one cutoff, not a limit over primes within a row. Each \(p\) contributes its log weight times \(p^{-2}\) times elementary Taylor polynomials in \(\log p\); the subtraction \(1/(s-1)\) is the principal pole with its exact coefficient, not a fitted square bias.

**Theorem.** The following are equivalent:
1. All nontrivial zeros of \(\zeta_K\) lie on \(\Re s=1/2\).
2. \(L_N(Y_N)\ll N+1+\log D/d\), with an absolute effective implied constant.
3. \(\limsup_{N\to\infty} L_N(Y_N)^{1/N}\le1\).

Equivalently use the quadratic row norm \(\big(\sum_m \binom Nm^2|b_{N,m}(Y_N)|^2\big)^{1/2}\), since the two norms differ by at most \(\sqrt{N+1}\); in particular they have exactly the same exponential growth rate. This is a squared-defect criterion, not a claim that every cell is nonnegative or exactly zero.

## 1. The two-coordinate escape rate

Write \(F\) for the untruncated germ. The difference
\[
 E_K(s)=-\zeta'_K(s)/\zeta_K(s)-\sum_p r_K(p)\log p\,p^{-s}
\]
is holomorphic on \(\Re s>1/2\) by absolute convergence of the terms with total residue-degree times exponent at least two. Thus \(F\) is meromorphic on the slit plane \(\mathbf C\setminus[1,\infty)\), because \(s(z)\) maps that plane onto \(\Re s>1/2\). The principal pole at \(s=1\) is canceled. For each nontrivial zero \(\rho\) with \(\Re\rho>1/2\), its pole in \(z\) has residue \(-m_\rho/d\), since \(ds/dz=-a/[2(s-1/2)]\). The reciprocal address and its escape factor are
\[
 t_\rho=\frac{a}{a-(\rho-1/2)^2},\qquad S_\rho=|t_\rho|+|1-t_\rho|.
\]
Each such \(t_\rho\) lies outside \([0,1]\) with \(\Re t_\rho>0\) (use \(1/2<\Re\rho<1\)), hence \(S_\rho>1\). Addresses can accumulate only at 0. If there is an off-line zero, the exact answer is
\[
 \limsup_{N\to\infty} L_N(Y_N)^{1/N}=\max_{\Re\rho>1/2} S_\rho.
\]
The right side is attained because \(S_\rho\to1\) as \(|\Im\rho|\to\infty\). Reflection ensures a zero on the right if there is one on the left.

**Proof of growth.** On a large positive-oriented \(t\)-circle, the coefficient \(b_{N,m}(\infty)\) is the contour integral, divided by \(2\pi i\), of \(F(1/t)t^{m-1}(1-t)^{N-m}\), by Laurent expansion. Deform the circle to the counterclockwise boundary of a thin stadium around \([0,1]\) plus the finitely many outside poles. Choose the stadium small enough to avoid poles on the contour; the boundary integral, in weighted row norm, costs \(O_{K,\varepsilon}((1+\varepsilon)^N)\), since
\(\sum_m\binom Nm |t|^m|1-t|^{N-m}=(|t|+|1-t|)^N\).
A pole outside contributes \((m_\rho/d)t_\rho^{m+1}(1-t_\rho)^{N-m}\) to cell \(m\), and thus \(O_\rho(S_\rho^N)\) to the weighted row norm. This proves the upper rate.

For the lower rate use any positive integers \(u,v\), the cells \(N=(u+v)j,\ m=uj\), and \(M=\max_{0\le x\le1}x^u(1-x)^v\). For these cells each outside pole contributes the exponential mode \(\lambda_\rho^j\) with \(\lambda_\rho=t_\rho^u(1-t_\rho)^v\), weighted by \((m_\rho/d)t_\rho\). If any \(|\lambda_\rho|>M\), make the contour thin enough that its rate per \(j\) is strictly smaller than the maximal mode. All poles of maximal modulus then appear outside. If distinct poles give the same \(\lambda\), the weights add with strictly positive real part; no alias cancels. For the distinct maximal modes, the Cesàro mean square after normalization by their common modulus to the power \(j\) tends to the sum of the squared merged weights, by the finite geometric-series identity. Therefore the limsup root of the cell is exactly the maximal mode modulus. The binomial factor contributes \(M^{-1}\) per \(j\), by Stirling.

For a particular address \(t_\rho\), put \(q=|t_\rho|/S_\rho\) and \(r=u/(u+v)\). The resulting rate from that mode, per row, is
\[
 \left(\frac{|\lambda_\rho|}{M}\right)^{1/(u+v)}
 =S_\rho\exp(-D_{\rm Ber}(r\Vert q)),\quad
 D_{\rm Ber}(r\Vert q)=r\log(r/q)+(1-r)\log((1-r)/(1-q)).
\]
Dyadic rationals alone approximate \(q\) arbitrarily well, so they recover \(S_\rho\) in the row limsup. An explicit sufficient mesh is \(|r-q|<\sqrt{q(1-q)\log S_\rho}\), since \(\log x\le x-1\) gives \(D_{\rm Ber}(r\Vert q)\le(r-q)^2/[q(1-q)]\). This is a joint-address phenomenon. The exact model \(t=(3+i)/5\) and its conjugate have both \(|t|,|1-t|<1\) but \(|t(1-t)|^2=2/25>1/16\); the balanced cell ray already detects them. These addresses correspond to model zeros in the open critical strip: \((\rho-1/2)^2=(-9+9i)/8\) and its conjugate. They are not asserted to be actual zeros.

## 2. Finite selected knots preserve the exponential rate

On \(|z|=1/3\), \(\Re s\ge1/2+\sqrt{3/2}>1+5/7\). Since \(r_K(p)\le d\), domination by the integer integral gives
\[
 |F(z)-F_Y(z)|\ll Y^{-5/7}(1+\log Y).
\]
Cauchy's estimate bounds the cell error by this quantity times \(3^m4^{N-m}\); summing with the binomial weights multiplies the bound by \(7^N\). Consequently for every \(Y_N\ge16^N\)
\[
 |L_N(Y_N)-L_N(\infty)|\ll
   (1+N)(7/16^{5/7})^N=o(1),
\]
using \(16^5>7^7\). The same bound applies to the norm of the difference of the weighted rows. It is uniform in the field. No estimate on gaps between split primes is used: each row needs only a cutoff beyond the threshold, and jumping farther only decreases the bound. A numerical implementation must still allow for finite-row cancellation; the tail estimate is not a floating-point precision bound.

## 3. Linear arithmetic benchmark under RH

Let \(\Xi_K\) be the pole-cleared Dedekind completion as in the [Pick note](grh_real_integer_pick_matrices_20261209/README.md), and let
\(\Phi(z)=a\,(\Xi'_K/\Xi_K)(s(z))/(2d(s(z)-1/2))\).
The centered entire completion is even of order one. Pair its Hadamard product by opposite centered zeros, including the central multiplicity, which is even; the linear exponential vanishes by evenness. Under RH the resulting terms of \(\Phi\) are positive multiples of \(t/(1-tz)\) with \(0<t\le1\). Thus its cells are nonnegative moments of \(t^m(1-t)^{N-m}\), and by the binomial theorem its weighted row sum is exactly \(\Phi(0)\) for every \(N\). Evaluating at \(s=2\) and using the absolute Euler sum or its sign gives \(\Phi(0)\ll1+\log D/d\), uniformly.

The difference \(F-\Phi\) is analytic on the slit plane without RH. Before multiplying by \(a/(2d(s-1/2))\) it is
\(E_K(s)-1/s-(\log D)/2\) minus the gamma log derivatives. For \(\sigma=\Re s>1/2\),
\[
 |E_K(s)|/d\ll 1+(2\sigma-1)^{-1}.
\]
For each prime and each exponent \(h\ge2\), the normalized weight is at most \(\log p\) by the sum of residue degrees, so bound by \(\sum_p\log p\,p^{-2\sigma}/(1-p^{-\sigma})\) and apply the elementary Chebyshev upper bound and partial summation. The gamma log derivatives divided by \(d\) are \(O(1+\log(2+|s|))\) in \(\sigma>1/2\), by the digamma estimate in this right half-plane.

In the inverse \(t\) chart take the stadium of distance \(\delta=1/(N+2)\) from \([0,1]\). There \(|s|\ll\delta^{-1/2}\) and \(\sigma-1/2\gg\delta\). On the horizontal portions this follows from
\(\Re\sqrt{1-1/t}\ge|\Im(1-1/t)|/(2\sqrt{|1-1/t|})=\delta/(2|t|^{3/2}|1-t|^{1/2})\).
On the caps \(\Re(1-1/t)\ge0\), so \(\Re\sqrt{1-1/t}\ge\sqrt{|1-1/t|/2}\gg\sqrt{\delta}\).
After including the \(t^{-1}\) factor of the contour, the pointwise absolute bound on the coefficient integrand before its polynomial is
\[
 \frac{|(F-\Phi)(1/t)|}{|t|}\ll
   \frac{1+\log D/d+\delta^{-1}}{\sqrt{|t||1-t|}} .
\]
The displayed denominator's reciprocal has uniformly bounded integral around the stadium: compare each horizontal piece to \([x(1-x)]^{-1/2}\) and each cap to \(O(\delta^{-1/2})\) over length \(O(\delta)\). Now the weighted sum of the polynomials in the integrand is at most \((1+2\delta)^N\le e^2\). The norm of the error row is therefore \(O(N+1+\log D/d)\), unconditionally. Combining with the full-completion row proves the claimed first-prime bound on RH. In fact the entire error calculation is independent of the field's zero set. The constants in these bounds can be extracted from the fixed contours and the elementary Chebyshev/gamma bounds.

**Open arithmetic target.** Prove the linear row norm, or just a subexponential row norm, directly from the split-prime coefficients. The proof above neither establishes that estimate independently nor proves the old prime-side inequality. Fixed ray measurements need not catch every off-line zero; the two-index row or a sufficiently rich family of ray ratios is what the argument certifies. This test changes the observable, not the unknown analytic input.

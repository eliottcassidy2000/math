# Conjugate Pollock pairs: all local factors and a prime-target integral census

Continue the [conjugate-pair elliptic surface](lagrange_pollock_binary_elliptic_generic_generator_conjugate_density_20261210.md) and the [ordinary two-term local law](pollock_binary_density_bsd_euler_product_20261210.md). For \(a,b\in\mathbb Z\), the trace of the two centered tetrahedral arguments \(a\pm b\sqrt{-3}\) is
\[
             \Psi(a,b)=a(a^2-9b^2-1)/3 .
\]
For positive integer \(n\), write \(\delta_p^*(n)=\lim_{K\to\infty}p^K\Pr(\Psi(a,b)\equiv n\bmod p^K)\) for independent Haar coordinates on \(\mathbb Z_p\). Every limit exists and is positive. In contrast to the ordinary binary problem, **all odd singular cells in this conjugate model are split**.

## Exact factors

At the good primes \(p\nmid6n(243n^2-4)\), the preceding elliptic count gives \(1-(a_p(E_n^*)+2)/p\) for \(E_n^*:y^2=x^3-27x-54+6561n^2\). The remaining factors are
\[
\begin{array}{c|l}
 \text{case}&\delta_p^*(n)\\\hline
 p=2&1/2+2\mathbf1_{4\mid n}\\
 p=3&1\\
 p\ge5,\ p\mid n&
 2-(1+2d_p)/p+d_p(1-1/p)(v_p(n)-1),
       \quad d_p=1+\left(\frac{-1}{p}\right)\\
 p\ge5,\ p\mid243n^2-4&
 1-4/p+(1-1/p)\big(v_p(243n^2-4)-1\big).
\end{array}
\]

For the odd bad factors use \(F=a(a^2-9b^2-1)=3n\). The derivatives are \(3a^2-9b^2-1\) and \(-18ab\).

* At \(p\mid n\), reduction is the union of the \(p\)-point line \(a=0\) and the \((p-1)\)-point hyperbola \((a-3b)(a+3b)=1\). Their \(d_p\) intersections are precisely the singular residue pairs. The regular count is \(2p-1-2d_p\). In each singular ball, \(a\) and \(c=a^2-9b^2-1\) are valid coordinates because the derivative of \(c\) in \(b\) is a unit. Both are divisible by \(p\), and \(F=ac\) exactly. This cell contributes zero if \(v_p(n)=1\), and \((1-1/p)(v_p(n)-1)\) otherwise.
* At \(p\mid243n^2-4\), there is one critical pair \((r,0)\) modulo \(p\) at the target, with \(3r^2=1\) and \(3n=-2r/3\bmod p\). The model \(E_n^*\) becomes \((x-3)^2(x+6)\), a split node (its tangent coefficient is 9), so its projective fiber has \(p\) points. Omit infinity and the two points at \(x=-3\), then omit the singular pair to count \(p-4\) regular points. Lift \(r\) to the root of \(3r^2=1\) with the indicated sign. With \(a=r+x\), take \(x'=x\sqrt{1+x/(3r)}\) and \(b'=b\sqrt{1+x/r}\) on the singular ball. These are bijections on the \(p\)-adic ball by the unit derivative and the square roots equal to 1 modulo \(p\). Then
\[
                    F-F(r,0)=3r(x')^2-9r(b')^2 .
\]
It is split since \(3\) is a square at this prime, as already shown by the existence of \(r\). Since \((3n)^2-F(r,0)^2=(243n^2-4)/27\), and the other signed difference is a unit, the target valuation in the cell is \(v_p(243n^2-4)\). This gives the final row.

In either split cell, after a unit linear change and removal of one \(p\) per coordinate, the normalized count for \(xy=t\) of finite target valuation \(v\) is \((v+1)(1-1/p)\): split by \(v_p(x)\in[0,v]\), each stratum having the same contribution. The discarded two target digits and two variable-ball factors cancel in the density. Here scaled target valuation is the original valuation minus two. At every \(p\ge5\) the explicit point \((-3n,n)\) is regular: if \(p\mid n\) its \(a\)-derivative is \(-1\), and otherwise its \(b\)-derivative is nonzero. This also directly verifies positivity.

At 3, for any fixed \(b\) and branch \(a=r+3u\), the difference \(\Psi(r+3u,b)-\Psi(r,b)\) as a polynomial in \(u\) has unit linear term modulo 3 and higher coefficients divisible by 3, so each branch gives Haar. At 2, use the four parity classes of \((a,b)\). The even/even class is Haar on \(2\mathbb Z_2\) by writing \(a=2u\); the even/odd class is Haar on \(4\mathbb Z_2\) by dividing the resulting output by 4, which leaves an odd linear coefficient and even higher coefficients. The odd/odd class is Haar on \(1+2\mathbb Z_2\) because the \(a\)-derivative is odd. In the odd/even class, refine \(a\) modulo 4: on \(a=r+4u\), the difference divided by 8 has odd linear coefficient and even higher coefficients. Its output coset is \(0\bmod8\) if \(b=0\bmod4\), and \(4\bmod8\) if \(b=2\bmod4\), by \(\Psi(r,b)\equiv-3rb^2\bmod8\). Thus this fourth class is Haar on \(4\mathbb Z_2\) too. The two other quarter-mass components combine to a half-Haar density, and the two \(4\mathbb Z_2\) components give the remaining half of the mass.

These factors were replayed by finite residue enumeration: all digits modulo \(2^7,3^4\), and all bad digits of valuation below the modulus exponent for \(p=5,7,11,13,17\) at exponent three. For the divided polynomial at 3, enumerate \(a\bmod3^{K+1}, b\bmod3^K\) when counting output digits modulo \(3^K\). Incorporating the finitely many bad factors into the [conjugate Euler product](lagrange_pollock_binary_elliptic_generic_generator_conjugate_density_20261210.md) does not change its central order, since each factor at 1 is positive. This gives the all-prime product with the same order \(3-r_n^*\).

## Integral conjugate pairs at prime targets

The conjugate arguments can be taken in the full Eisenstein integer ring, but half-integral coordinates supply no additional solutions. Indeed if \(a=A/2,b=B/2\) with both \(A,B\) odd, the equation becomes
\[
             A(A^2-9B^2-4)=24n,
\]
impossible modulo 8 because the left side is \(4\bmod8\). Thus integral conjugate arguments always reduce to \(a,b\in\mathbb Z\).

For a prime target \(n=p>3\), up to exchanging the two arguments, the only integral conjugate pair is the universal pair \((a,b)=(-3p,p)\), **except** when \(p=9b_0^2-8\) for a positive integer \(b_0\); then \((-3,b_0)\) is the sole extra pair. To check it, \(a\mid3p\), so test \(a=\pm1,\pm3,\pm p,\pm3p\) in
\[
                 9b^2=a^2-1-3p/a .
\]
For \(\pm1\) the value is negative or fails divisibility by 9. For \(a=3\), \(8-p\) fails (the only positive cases are \(p=5,7\)); for \(a=-3\) it is \(8+p\), exactly the stated exception. For \(a=\pm p\) the values \(p^2-4,p^2+2\) lie strictly between adjacent squares; for \(a=3p\), \(9p^2-2\) does so too. Only \(a=-3p\) gives \(9p^2\). For example \(p=73\) has the extra pair \((-3,3)\).

There are at most \(O(\sqrt X)\) candidate exceptional primes up to \(X\), so a density-one set of primes has just the universal integral conjugate pair even though the elliptic curve yields infinitely many rational conjugate pairs for every target. The integrality assertion is about quadratic-field conjugate arguments, not representations by two positive tetrahedral numbers.

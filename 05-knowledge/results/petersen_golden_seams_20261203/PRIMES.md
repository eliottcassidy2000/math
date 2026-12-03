# Real nonvanishing and square-root oscillations for the Fibonacci prime race

**PROVED.** The completed degree-four Artin function attached to the golden quintic is positive at every real argument. Either a lower bound or an upper bound of square-root size up to $X^\varepsilon$ for the Fibonacci prime race implies GRH for this particular function. After adding the square-root term, the race has excursions of both signs on the square-root scale unconditionally. The one-sided bounds themselves remain **OPEN**.

Write $E=\mathbb Q[x]/(x^5-5x^3+5x-3)$. Its splitting group acts by affine permutations of five addresses. Let $\chi(g)=\#\operatorname{Fix}(g)-1$, let $L(s)=L(s,\chi)=\zeta_E(s)/\zeta(s)$, and define

$$
 A(X)=\sum_{\substack{p\le X\\p\equiv1\pmod 5}}
       \left(5\,\mathbf1_{p\mid F_{(p-1)/5}}-1\right)\log p.
$$

The prior prime test identifies this with the prime trace, and the prior ray computation gives the conductor $q=5^7$. We use the monomial realization as a nontrivial finite-order Hecke character to obtain an entire completed $L$-function of order one. Real place counts for the quintic are $r_1=1,r_2=2$. The quotient of the two completed Dedekind zetas gives root number $+1$ and two complex gamma factors. Up to a fixed positive factor the completion is
$\Lambda(s)=c^{-s}\Gamma(s)^2L(s)$, where $c=4\pi^2/\sqrt q$, and $\Lambda(s)=\Lambda(1-s)$. [Inherited Frobenius, conductor and Fibonacci test](../golden_colors_quintic_euler_20261203/PRIME_PHASE.md) · [Euler factors and Hecke induction](../golden_colors_quintic_euler_20261203/README.md)

## A hand bound for the full Mellin kernel

Write $L(s)=\sum_{n\ge1}a_n n^{-s}$. The inverse local polynomials give the following ordinary Euler series, with $z=p^{-s}$. These coefficients differ from the traces in the logarithmic derivative.

| Frobenius on five addresses | Local series |
|---|---|
| Identity | $(1-z)^{-4}$ |
| Nonidentity translation | $(1-z)/(1-z^5)$ |
| Affine involution | $(1-z^2)^{-2}$ |
| Order four | $(1-z^4)^{-1}$ |
| Ramified $p=5$ | $1$ |

Every nonzero coefficient has $n\equiv1\pmod5$ and $|a_n|\le\sqrt n$. For the support, an involution has $p\equiv-1\pmod5$ and an order-four phase has $p\equiv\pm2\pmod5$. For the size estimate apply multiplicativity. At split primes $a_{p^j}=\binom{j+3}{3}\le4^j\le p^{j/2}$, since the only candidate split prime below 16 is 11 and $F_2=1$. At an involution $a_{p^{2j}}=j+1\le p^j$. The other nonramified coefficients have absolute value at most one.

Define
$$
 T(t)=2\sum_{n\ge1}a_n K_0(2\sqrt{cnt}).
$$
The Mellin transform equals $\Lambda(s)$ on $\Re s>1$, by the integral for the modified Bessel function. Mellin inversion and the functional equation give $T(t)=t^{-1}T(1/t)$. Indeed the completed function is entire and decays on bounded vertical strips by the gamma factors and vertical-strip polynomial growth for the Hecke function. The contour can therefore be reflected without a residue. [Bessel Mellin integral](https://dlmf.nist.gov/10.43.E19)

For $t\ge1$ put $z=2\sqrt{ct}\ge4\pi/5^{7/4}>3/4>\log2$. From $K_0(z)=\int_0^\infty e^{-z\cosh v}dv$ and $\cosh v\ge1$ we obtain
$$
 K_0(z\sqrt n)/K_0(z)\le e^{-z(\sqrt n-1)}
                 \le 2^{1-\lfloor\sqrt n\rfloor}.
$$
[Bessel integral representation](https://dlmf.nist.gov/10.32.E9)

The least nontrivial prime power with a nonzero coefficient is 11. Therefore any negative coefficient below 100 occurs at a single prime $p\equiv1\pmod5$, where it is at least $-1$. The five possible primes are $11,31,41,61,71$. Their total dyadic majorant is $47/128$. In the block $m^2\le n<(m+1)^2$ there are at most $(2m+5)/5$ integers congruent to 1 modulo 5, each with $|a_n|<m+1$. Summing the dyadic bound for all subsequent blocks gives
$$
 \frac15\sum_{m=10}^\infty (2m+5)(m+1)2^{1-m}=\frac{41}{160}.
$$
Keeping $a_1=1$ and discarding all other positive terms gives the strict positive margin
$$
 T(t)\ \ge\ 2K_0(2\sqrt{ct})\left(1-\frac{47}{128}-\frac{41}{160}\right)
       =\frac{241}{640}\,2K_0(2\sqrt{ct})\qquad(t\ge1).
$$

Reciprocity now gives positivity for every $t>0$ and rapid decay at both ends. The integral of $T(t)t^{s-1}$ converges for every $s$ and is positive for real $s$. In particular $L(1/2)>0$. More geometrically, $\Lambda(1/2+z)/\Lambda(1/2)$ is the bilateral Laplace transform of a symmetric probability density on $u=\log t$, proportional to $e^{u/2}T(e^u)$. All even central derivatives are positive, and its restriction to the symmetry line is the characteristic function of that density. The positions of its nonreal zeros require additional information.

## The real residue and a one-sided criterion

Let $P(s)=\sum_{p\ne5}\chi(g_p)(\log p)p^{-s}$, and let $D_\eta(s)=-L_\eta'(s)/L_\eta(s)$ with the Euler factor at 5 omitted throughout. Set $\eta_2(g)=\chi(g^2)$. Coefficient comparison gives
$$
 P(s)=D_\chi(s)-D_{\eta_2}(2s)+H(s),
 \qquad \Re s>1/3,
$$
by meromorphic continuation. The remainder is an absolutely convergent series supported on prime powers of exponent at least three in that half-plane. For the multiplier $a\in\mathbb F_5^\times$, one has $\eta_2=\chi+4\mathbf1_{a=-1}$. In terms of an order-four character $\xi$ on the multiplier,
$4\mathbf1_{a=-1}=1-\xi+\xi^2-\xi^3$.
Hence $D_{\eta_2}$ has residue $+1$ at 1 from the principal character. The other factors are regular and nonzero there. On the rest of the line $\Re s=1$ all the participating Hecke and Dirichlet functions are also regular and nonzero.

As a result, $P(s)$ has real residue $-1/2$ at $s=1/2$. It is analytic on the real interval $s>1/2$ by the kernel theorem. At a nonreal zero $\rho$ of $L$ with $\Re\rho\ge1/2$, its residue is $-m_\rho$, the negative vanishing order. The previous positive contribution $+\sqrt X+o(\sqrt X)$ to the prime-power sum and the negative real residue of the prime-only series come from the same involution sector. For the surrounding theory of prime races for analytic $L$-functions, see [Devin](https://arxiv.org/abs/1706.06394).

The Mellin transform of $A(X)$ with measure $X^{-s-1}dX$ is $P(s)/s$ initially for $\Re s>1$. Suppose either $A(X)\le C X^\alpha$ eventually or $A(X)\ge-C X^\alpha$ eventually, for some $\alpha>1/2$. After choosing the sign, $B(X)=C X^\alpha\pm A(X)$ is eventually nonnegative and its Mellin transform is analytic on the real interval $s>\alpha$. Landau's positivity argument implies convergence throughout $\Re s>\alpha$. To see the argument, discard a bounded initial interval. At a real point to the right of the abscissa of convergence the Taylor expansion towards the left has nonnegative integrands in every coefficient, by expanding $e^{h\log X}$. If the real abscissa were regular, a Taylor disk would extend past it and monotone convergence would contradict its definition. Thus no complex zero of $L$ can have real part above $\alpha$.

Taking every $\alpha=1/2+\varepsilon$ and using the functional equation proves that **either one-sided estimate implies GRH for this $L$**. Conversely its GRH gives the usual two-sided estimate by the fixed-conductor explicit formula for the logarithmic derivative and removing prime powers. Equivalently the absence of a one-sided bound on a given scale follows from any zero strictly to its right.

## Oscillations of the corrected prime sum

Put $R(X)=A(X)+\sqrt X$. Its Mellin transform
$$
 M(s)=P(s)/s+1/(s-1/2)
$$
is regular at the real point $1/2$. Unconditionally,
$$
 \liminf_{X\to\infty} R(X)/\sqrt X<0<
 \limsup_{X\to\infty} R(X)/\sqrt X.
$$

If a zero lies to the right of the critical line, the one-sided argument already makes both excursions unbounded on every $X^\alpha$ scale with $1/2<\alpha<\Re\rho$ for such a zero $\rho$. Otherwise choose a zero $\rho=1/2+i\gamma$. Hadamard factorization gives existence. A zero-free entire function of order one is an exponential of a linear polynomial, and symmetry would force a constant, contrary to the positive second central derivative. Real positivity gives $\gamma\ne0$.

In the latter case one obtains the more precise bounds
$$
 \limsup R(X)/\sqrt X\ge m_\rho/|\rho|,\qquad
 \liminf R(X)/\sqrt X\le -m_\rho/|\rho|.
$$
Indeed, if $C\sqrt X\pm R(X)$ is eventually nonnegative, its Mellin transform is absolutely convergent for $\Re s>1/2$ by the same Landau argument. Discarding the bounded initial interval adds an entire function. On the real line the transform has residue $C$ at $1/2$, whereas at $\rho$ its residue has absolute value $m_\rho/|\rho|$. At $s=\sigma+i\gamma$ the absolute value of the integral from the nonnegative tail is at most its value at real $\sigma$. Multiply by $\sigma-1/2$ and take the right limit to obtain $m_\rho/|\rho|\le C$. Applying this to both signs proves the bounds. In particular, the real prime-square correction has fluctuations of its own size around it, even after its coefficient is determined exactly.

### An explicit unconditional amplitude

In fact
$$
 \liminf_{X\to\infty} A(X)/\sqrt X<-7/6,\qquad
 \limsup_{X\to\infty} A(X)/\sqrt X>-5/6.
$$
The off-line case already gives unbounded excursions. In the remaining case the paired Hadamard product for the even completion gives, for $j>1$,
$$
 B_j=\frac{1}{2j-1}\frac{\Lambda'}{\Lambda}(j)
 =\sum_{\gamma>0}\frac{m_{1/2+i\gamma}}{(j-1/2)^2+\gamma^2}.
$$
The inverse-square sum converges because the completion has order one. Pairing opposite zeros leaves a constant exponential factor by evenness. If all zeros had $|\rho|\ge6$, every $\gamma^2$ would be at least $143/4$ and the termwise ratios would give $B_3/B_4\le8/7$.

Here $B_3/B_4>8/7$ follows from two absolutely convergent Euler sums. Put $D_j=L'(j)/L(j)$ and $b=\log(1/c)-2\gamma_E$, where $\gamma_E$ is Euler's constant. Using the logarithmic derivative of the gamma factors, the desired inequality is
$$
 49(b+3+D_3)-40(b+11/3+D_4)
 = 9b+1/3+49D_3-40D_4>0.
$$
We have $1/c>7$ and $\gamma_E<H_4-\log4<0.7$, hence $b>0.5$. All nonzero prime-power traces start at 11, and each has absolute value at most four. Thus $|D_j|\le4\int_{10}^{\infty}(\log t)t^{-j}dt$, giving $|D_3|<0.06$ and $|D_4|<0.004$. Substitution proves strict positivity. Some $|\rho|<6$ follows in the on-line case, and the residue comparison gives the claimed unconditional amplitude. This locates a zero only in the indicated branch of the argument. Both inequalities about $A$ hold in either branch.

**FINITE-EXACT.** The prime-only race first becomes positive at 461. Through 1000 its successive strict signs begin at $11^-,461^+,641^-,691^+,761^-,881^+,941^-,991^+$. The verifier compares integer products representing $e^{A(X)}$, without numerical logarithms. From this directory run `python3 prime_check.py` to reproduce the finite signs and the rational kernel margin.

## A stronger concurrent certificate

**PROVED with validated zero enclosures in the linked packet.** For this same \(A(X)\), three critical-line zeros and bounds at the pairwise differences of their signed ordinates give
\[
 \liminf A(X)/\sqrt X<-2.0845,\qquad
 \limsup A(X)/\sqrt X>0.0845 .
\]
Thus the original prime sum itself takes both signs infinitely often. The elementary low-zero bound above supplies smaller explicit excursions using only hand estimates. The stronger bound uses the separate numerical certificate. Neither excursion estimate supplies the missing upper bound on absolute growth. [Integral bounds, zero enclosures and the amplified oscillation argument](../golden_prime_seams_20261203/PRIME.md)

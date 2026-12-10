# Binary Pollock densities and a central-rank Euler product

For \(n>0\), put \(\Theta(x)=(x^3-x)/6\), the centered tetrahedral polynomial (using Haar \(x\in\mathbb Z_p\) at a local prime). Let \(\delta_p(n)=\lim_{k\to\infty}p^k\Pr(\Theta(x)+\Theta(y)\equiv n\bmod p^k)\), with \(x,y\) independent Haar. This note concerns **two** summands, as a local model for [Pollock's five-summand question](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral); it does not deduce positive integer representations from local ones.

The unexpected link is to the elliptic curve
\[
 E_n:\quad Y^2=X^3-3X+2-243n^2.
\]
All \(\delta_p(n)\) are positive. If \(p\nmid 6n(243n^2-4)\) and \(a_p(E_n)=p+1-\#E_n(\mathbb F_p)\), then
\[
 \delta_p(n)=1-\frac{a_p(E_n)+1+\chi_{-3}(p)}p. \tag{1}
\]
For the deformation \(\mathcal P_n(s)=\prod_p(1+(\delta_p(n)-1)p^{1-s})\), initially absolutely convergent for \(\Re s>3/2\), this gives the exact continuation
\[
 \boxed{\displaystyle
 \mathcal P_n(s)=
 \frac{G_n(s)}{L(E_n,s)\,\zeta(s)\,\zeta(2s-1)\,L(s,\chi_{-3})},
 \qquad G_n\text{ holomorphic for }\Re s>5/6,\quad G_n(1)>0 .
 } \tag{2}
\]
Consequently the order of this regularized local-density product at \(s=1\) (negative for a pole) is precisely \(2-\operatorname{ord}_{s=1}L(E_n,s)\). Modularity gives analytic continuation here unconditionally; replacing analytic rank by Mordell–Weil rank is the separate BSD assertion. This is a statement about the continuation of the deformed product, not an ordinary central Euler-product limit.

## 1. The cubic curve is exactly the good-prime count

Write \(f(x)=x^3-x,\ T=6n\), and \(u=x+y,\ v=x-y\). For \(p\ge5\), the binary equation is \(u(u^2+3v^2-4)=4T\). If \(T\not\equiv0\bmod p\), write \(x'=1/u,\ y'=v/u\) to obtain
\[
 3y'^2=4T x'^3+4x'^2-1,\qquad x'\ne0.
\]
Its projective cubic becomes \(E_n\) via \(X=1+18n x'\), \(Y=27n y'\). The omitted points are the one at infinity and \(1+\chi_{-3}(p)\) on \(x'=0\). The discriminant of the integral equation is \(-432\cdot243n^2(243n^2-4)\), so at good primes the modulo-\(p\) count is \(p-1-\chi_{-3}(p)-a_p(E_n)\). Every pair is smooth and each subsequent Hensel step multiplies the count by \(p\); this proves (1).

For a direct nonsingular-positivity proof at every \(p\ge5\), let \(I=f(\mathbb F_p)\) and \(\tau=\chi_{-3}(p)\). Off-diagonal collisions lie on \(x^2+xy+y^2=1\), which has \(p-\tau\) points by the elementary quadratic norm count. Let \(D=1+(\frac3p)\) be the number of diagonal points, also the number of critical roots of \(f\). A critical value has a double root \(r\) and the simple root \(-2r\), whose derivative is 3, and the two critical values are distinct if they exist. Thus the numbers of two-point fibers and three-point fibers are \(D\) and \((p-\tau-3D)/6\) respectively, and \(|I|=(2p+\tau)/3\). Every value has a regular preimage. At each target there are at least \(2|I|-p=(p+2\tau)/3\) distinct first values in the intersection with the translated image set, each realizing a nonsingular pair. So the regular contribution to \(\delta_p(n)\) alone is at least \((p+2\tau)/(3p)\).

## 2. All exceptional digits and prime-power lifts

For \(p\ge5\), a singular residue pair has both coordinates congruent to roots of \(3r^2=1\). Lift them uniquely to \(r,s\in\mathbb Z_p\), set \(D_0=T-f(r)-f(s)\), and consider their two residue balls. For \(z\in p\mathbb Z_p\),
\[
 f(r+z)=f(r)+3r\,\big(z\sqrt{1+z/(3r)}\big)^2 .
\]
Choose the square root congruent to 1. The change of coordinate is bijective on the ball and at every finite level, since its derivative is a unit congruent to 1 and it is identity modulo \(p^2\) there. Apply the same change at \(s\). The cell becomes the binary nondegenerate quadratic form \(3rU^2+3sV^2\) at target \(D_0/p^2\), after factoring \(p\) from each coordinate. The cell contributes zero at levels \(k\ge2\) unless \(p^2\mid D_0\). Otherwise its level-\(k\) contribution to the normalized density is precisely \(p^{-(k-2)}\) times the number of solutions of the quadratic congruence mod \(p^{k-2}\). The two lost digits in the equation and the two variable-ball factors cancel.

The form is split if \((\frac{-rs}p)=1\). Up to a unit and an invertible linear change, it is the product \(UV\); if the valuation of its target is \(v\) less than the quadratic modulus exponent \(K=k-2\), its normalized count is \((1-1/p)(v+1)\). For target zero modulo \(p^K\) it is \(1+K(1-1/p)\). These follow by grouping by \(v_p(U)\). In the nonsplit case it is a unit times the norm from the unramified quadratic extension. For \(v<K\), parity of \(v\) gives zero if odd and \(1+1/p\) if even: a normalized unit norm fiber has the latter count by surjectivity and norm-kernel size, and scaling both variables cancels the density cost of removing an even valuation. For target zero mod \(p^K\) the count is \(p^{2\lfloor K/2\rfloor-K}\). No value \(D_0=0\) occurs for positive integer \(n\): the opposite-root critical sum is zero and the same-root sums have square \(16/27\), not a rational square. These formulas thus give the limits at all relevant targets.

In particular put \(\tau=(\frac{-3}p)\) and \(\sigma=(\frac3p)\). The exact factors at odd bad primes are:

| Bad prime | Binary density |
|---|---|
| \(p\mid n,\ \sigma=-1\) | \(2-\tau/p\) |
| \(p\mid n,\ \sigma=1,\ v=v_p(n)\) | \(2-(4+\tau)/p+2(1-1/p)(v-1)\) |
| \(p\mid243n^2-4,\ \tau=1,\ v=v_p(243n^2-4)\) | \(1-4/p+(1-1/p)(v-1)\) |
| \(p\mid243n^2-4,\ \tau=-1,\ v=v_p(243n^2-4)\) | \(1+(1+1/p)\mathbf1_{2\mid v}\) |

For the first two rows, modulo \(p\) the zero-target fiber is the union of the line \(x+y=0\) and the conic \(x^2-xy+y^2=1\). They meet in \(1+\sigma\) points, precisely the singular residue pairs. When there are two, both are split. For the last two rows, the target is nonzero and the projective cubic has one node. Necessarily \(\sigma=1\). The split character of the node is \(\tau\): the Weierstrass cubic becomes \((X+1)^2(X-2)\), with tangent coefficient \(-3\). The projective count is \(p+1-\tau\) (normalize to \(\mathbb P^1\) and replace the preimages of the node by one point); removing the \(2+\tau\) excluded points and the singular pair gives \(p-2-2\tau\) regular points. The critical-target difference has valuation \(v_p(243n^2-4)\) because \(27T^2-16=4(243n^2-4)\) and the other critical factor is a unit. This yields the listed contributions. For example at \(p=11\), targets \(n=11\) and \(121\) have respective factors \(19/11,39/11\).

At \(p=2\), even \(x=2u\) gives the measure-preserving bijection \(u\mapsto u(4u^2-1)/3\) onto \(\mathbb Z_2\). For odd \(x=1+2u\), \(\Theta(x)=(2/3)u(u+1)(1+2u)\), and each branch of \(u\) modulo 2, after dividing the output by 4, is measure-preserving onto \(\mathbb Z_2\) (for \(u=2v\) the polynomial is \(v(2v+1)(4v+1)/3\), and the other branch follows from \(x\mapsto-x\)). The one-term law is the equal mixture of Haar on \(\mathbb Z_2\) and \(4\mathbb Z_2\). For two terms this gives \(\delta_2(n)=3/4+\mathbf1_{4\mid n}\). At \(3\), on any of the three branches \(x=r+3u\), the divided cubic has a unit linear coefficient modulo 3 and higher coefficients divisible by 3, so gives Haar and \(\delta_3(n)=1\). For any number \(j\) of terms, these two factors are \(1-2^{-j}+2^{2-j}\mathbf1_{4\mid n}\) and 1, respectively.

All 4,360 target digits for \(p=5,7,11,13\) at exponents 2 and 3 were independently checked by cyclic convolution of the one-coordinate histogram against the quadratic-ball formula, including both split and anisotropic bad digits.

## 3. Regularizing the product

At a good prime put \(u=p^{-s}\) and \(a=a_p(E_n)\). The factor of \(\mathcal P_n\) is \(1-(a+1+\chi_{-3}(p))u\), by (1). Compare it with
\[
 (1-a u+p u^2)(1-u)(1-\chi_{-3}(p)u)(1-p u^2).
\]
The first and last factors cancel their \(p u^2\) terms. The difference from the desired factor is
\[
 O\big(p^{1/2}|u|^2+p^{3/2}|u|^3+p^2|u|^4\big),
\]
by Hasse's bound. Hence the product of the factor-by-factor ratios converges absolutely and locally normally on \(\Re s>5/6\). None of the denominators vanish there (the inverse elliptic factors have their zero radii at real part \(1/2\) or smaller). Include the finitely many bad primes in the same ratio using actual local factors. Every ratio at \(1\) is positive by the proved local positivity and the local elliptic bounds, so the convergent \(G_n(1)>0\). The remaining four products equal the denominator in (2) in the common domain of absolute convergence. The [modularity theorem](https://www.ams.org/jams/2001-14-04/S0894-0347-01-00370-8/S0894-0347-01-00370-8.pdf) continues \(L(E_n,s)\), proving (2). The two zeta poles are at the same point but arise from distinct local corrections. In particular, writing \(r=\operatorname{ord}_{1}L(E_n,s)\), the leading coefficient of \((s-1)^{2-r}\) in \(\mathcal P_n\) is \(2G_n(1)/(L^*(E_n,1)L(1,\chi_{-3}))\).

The [four-term Pollock local law](https://github.com/eliottcassidy2000/math/commit/993edf20f2acab56097151b65f3205b95c422bc3) suggested exploiting pair-sum coordinates before applying any generic bounds. The [marked Frobenius density](https://github.com/eliottcassidy2000/math/commit/d96c64bf40836e6740d14ed0e4c5e473ae6712a0) suggested separating singular depths of the \(p\)-adic target instead of treating every bad prime as one case. The classical modular image-set computation is also used in [algorithms for few tetrahedral numbers](https://doi.org/10.1007/978-3-031-63021-7_20); here it supplies the regular cells, and the binary curve and its \(L\)-factor describe what this local readout can retain about the rank problem.

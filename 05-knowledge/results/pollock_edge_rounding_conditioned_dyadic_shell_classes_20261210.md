# The Pollock second rounding band is absent on half the shell classes

Dec 10, 2026. This refines the [signed-total two-band marginal law](https://github.com/eliottcassidy2000/math/commit/17c7943126bcdc1d6c6e2fcc973937be46ada299), and is different from the [joint upper/lower edge law](https://github.com/eliottcassidy2000/math/commit/6e0b6de0). The conditional upper edge depends strongly on the congruence class of the **shell energy**, even after fixing the signed total. The familiar \(1/12\) second-band weight is the average of four very unequal weights.

Fix the total residue \(r\) and use that note's signed shell \(M=r+2n,\ Q=M-r^2/5\), contact \(k=\lfloor\sqrt{4Q/5}+r/5\rfloor\), and normalized loss \(Z=4(C_{\mathbb R}-C_{\mathbb Z})/(15Q)\). Put \(D_r=(r-r^2)/2\) and \(c=n+D_r\bmod4\). Condition on one shell class \(c\). Then the limiting law is
\[
  (1-\rho_c)\operatorname{Unif}[0,1]+\rho_c\operatorname{Unif}[1,2],\qquad
 \rho_c=\begin{cases}
 0&c\text{ odd},\\
 7/24&c\equiv 2-2r\pmod4,\\
 1/24&c\text{ the other even class}.
 \end{cases}
\]
For the ordinary \(r=0\) shell, \(n=A\): odd \(A\) never drops the extra coordinate, \(A\equiv0\bmod4\) drops with limiting probability \(1/24\), and \(A\equiv2\bmod4\) with \(7/24\). The corresponding conditional mean of \(Z\) is \(1/2+\rho_c\). Conditioning further on any fixed odd-modulus address changes none of these weights.

## Exact dyadic count

Write \(L=r-k\). For odd \(L\) the complementary section is always representable ([the three-square criterion used in the source](https://doi.org/10.1090/S0002-9939-1957-0085275-8)). For even \(L\) put \(t=L/2\); the complementary ternary norm to test is
\[
 N=M-k^2-L^2/4=2(n+D_r)+4rt-5t^2.
\]
If \(t\) is odd (one quarter of contacts), \(N\) is odd, so the only forbidden class is \(N=7\bmod8\). As \(t^2\equiv1\bmod8\), this occurs identically precisely if \(c\equiv2-2r\bmod4\).

For \(t=2u\) (another quarter of contacts), the norm is \(2D\) with \(D=n+D_r+4ru-10u^2\). When \(c\) is odd, \(D\) is odd and the norm has valuation 1, never forbidden. Otherwise, the two parities of \(u\) occur equally often: one makes \(D=2\bmod4\), the other \(D=0\bmod4\). In the first case the forbidden class is \(D=14\bmod16\), of probability \(1/4\) conditional on that congruence modulo 4. In the second case allowable forbidden valuations are \(v_2(D)=2j-1\) with \(j\ge2\) and odd unit \(7\bmod8\). The conditional mass is \(\sum_{j\ge2}4^{-j}=1/12\). Their mean is \(1/6\), contributing \(1/24\) after the contact weight \(1/4\).

More generally, condition on \(n+D_r=c\bmod 2^b\), \(b\ge2\). The exact second-band weight is
\[
 \frac14\,1_{\{c\equiv2-2r\bmod4\}}+
 \frac14\sum_{j\ge1} 2^{-(2j+2-b)_+}
   \Pr_u\{c+4ru-10u^2\equiv 7\cdot2^{2j-1}
                  \pmod{2^{\min(b,2j+2)}}\}.
\]
Here \(u\) is Haar in \(\mathbb Z_2\); each probability is just a finite residue count. For \(2j-1\ge b\) the congruence under the sum becomes the single fixed test \(c+4ru-10u^2=0\bmod2^b\); the remaining weights form a geometric series. This gives an exact rational algorithm for any prescribed dyadic class.

Each fixed residue of \(k\) and each allowed residue progression of \(n\) is asymptotically independent of the fractional rounding phase, by counting integers in the contiguous \(n\)-interval cut out by one contact and phase interval as in the source note. For a fixed dyadic depth \(b\), the compatibility tests in the sum are periodic in \(k\) with bounded period depending on \(b\), even for the tail. Counting all relevant valuation levels incurs \(O_{r,b}(\sqrt X\log(2X))\) error before normalization; the source's \(O(Q^{-1/4})\) difference between geometric rounding and actual normalized cubic loss gives \(O_{r,b}(X^{-1/4})\) empirical CDF error by the same slab argument. An odd modulus is independent by CRT. The conclusion is for the signed unconstrained shell, or positive adjusted indices when the center is large enough, not full Pollock coverage.

A direct discrete check tabulated the contact drops for nine signed totals and \(100\le n\le500000\). Both odd classes had exactly zero drops; the empirical even-class rates were near \(0.040\) and \(0.290\), approaching the exact \(0.04166\ldots\) and \(0.29166\ldots\).

## Archive transfers

- [Walsh–Legendre arc usage](https://github.com/eliottcassidy2000/math/commit/b84b69faa593534bbd09fb0972548c456fc320ff) suggested retaining a low-modulus address instead of averaging the sign or jump away.
- [Adjacent shell imbalance](https://github.com/eliottcassidy2000/math/commit/9b4bf3473a560f6b797644a92fd1944ee66fa31b) suggested testing conditional shell measures rather than a pooled one; here the pooled mixture hides an exact absent band.
- [Tournament trace linearity](https://github.com/eliottcassidy2000/math/commit/183e90f71a443bf03cbf9c6fe5376187104f2d11) suggested separating the exact low-order dependence from higher corrections. The contact count depends only on the displayed congruences before the smaller cubic localization error is applied.

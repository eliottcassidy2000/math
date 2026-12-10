# A square-root-log bank of equal pair centers is enough for positive density

2026-12-10 · Lagrange

**PROVED.** A bank of \(O(\sqrt{\log X})\) equal pair centers, chosen at scale \(X\), represents \(\gg X\) distinct integers up to \(X\) by
\[
 4T(a)+a(u^2+v^2)+T(c),\qquad T(x)=(x^3-x)/6,\qquad 0\le u,v<a,\ c\ge1.
\]
Together with the [single-center upper bound](https://github.com/eliottcassidy2000/math/commit/ff0347761045a75dcf43e73ea9e592da46fbb3b3), this gives the exact order \(\sqrt{\log X}\) of the smallest bank that can cover a positive fraction bounded away from zero. It does not show that a bank of this size covers density one or each prescribed target.

## One-center mass and two-center collision

Set \(Y=X^{1/3}\); choose distinct prime centers \(a,b\in[\delta Y,2\delta Y]\) with a fixed small \(\delta>0\). At center \(a\) keep one \(c\in[1,a]\) from each residue in the image of \(T(c)\bmod a\), and use the sums of two squares \(s\le(a-1)^2\). Call the resulting set \(S_a\). Its values lie below \(X\) by choice of \(\delta\) and number \(\gg X/\sqrt{\log X}\), uniformly, by the cited cubic-image and Landau counts. We prove the uniform collision bound
\[
 |S_a\cap S_b|\ll X/\log X\quad(a\ne b).
\]

For singleton indices \(c,d\), put \(A=4T(a)+T(c)\), \(B=4T(b)+T(d)\) and \(\Delta=A-B\). The simultaneous congruences \(N\equiv A\bmod a,\ N\equiv B\bmod b\) restrict \(N\) to one progression \(N=N_0+ab k\). The eligible \(k\)'s lie in an interval of length \(O(Y)\). Its two quotients \(s=(N-A)/a,\ t=(N-B)/b\) are integral affine functions of \(k\).

When \(\Delta\ne0\), sieve by primes \(\ell\equiv3\bmod4\) with \(\ell\nmid 6ab\Delta\). A sum of two squares cannot have \(\ell\)-valuation exactly one. For either quotient this excludes \(\ell-1\) residue classes of \(k\bmod\ell^2\), and the two exclusions are disjoint since their reductions have different roots modulo \(\ell\) (use \(N-A\) and \(N-B\)). Thus the sifting density is \(2(\ell-1)/\ell^2\). Its cumulative dimension is one, as these primes have reciprocal mass \(\tfrac12\log\log z+O(1)\).

The elementary Selberg calculation of the [prime center-palette sieve](pollock_prime_center_palette_sieve_lower_bound_20261210.md) applies also to these square moduli: for a squarefree \(q\) of sifted primes the remainder is \(O(\prod_{\ell\mid q}2(\ell-1))=O(q^2)\) when counting one interval by classes modulo \(q^2\). With weight cutoff \(D=Y^{1/20}\) and prime cutoff \(z=D^\epsilon\) for small fixed \(\epsilon>0\), the expanded error is \(O(D^8)\); the weight bound \(|\lambda_q|\le q\) suffices. At least half of the full Euler product defining the main denominator is contributed by \(q\le D\) (the product-weight mean of \(\log q\) is \(O(\log z)\)). The resulting upper bound for one pair \(c,d\) is
\[
 \ll \frac{Y}{\log Y}\prod_{\ell\mid 6ab\Delta}(1+2/\ell)+Y^{2/5}.
\]
Here the product can overcharge bad primes; at the good primes the removed local factors are \((1-2(\ell-1)/\ell^2)^{-1}=1+2/\ell+O(\ell^{-2})\).

## Average the bad primes instead of taking their maximum

The fixed factors from \(6ab\) are bounded. For \(\Delta\ne0\), expand \(\prod_{\ell\mid\Delta}(1+2/\ell)\) as \(\sum_{q\mid\Delta,\ q\ {\rm squarefree}}2^{\omega(q)}/q\). The terms \(q>Y^{1/2}\) total \(O(Y^{-1/4})\) per pair, since \(|\Delta|\ll Y^3\) and \(\sum_{q\mid\Delta}2^{\omega(q)}\ll_\epsilon|\Delta|^\epsilon\) for any fixed \(\epsilon>0\). The primes 2 and 3 may be removed at bounded cost. For squarefree \(q\le Y^{1/2}\) coprime to 6, fixing \(d\bmod q\) gives at most \(3^{\omega(q)}\) possibilities for \(c\bmod q\), by the nonzero cubic coefficient of \(T(c)\) in every field. In the \(O(Y)\)-square of singleton indices this gives \(O(Y^2 3^{\omega(q)}/q)\) pairs. Summing against \(2^{\omega(q)}/q\) costs only \(O(Y^2)\), since \(\prod_\ell(1+6/\ell^2)\) converges. Thus the total nonzero-displacement contribution is \(O(Y^3/\log Y)\).

If \(\Delta=0\), use the unsieved \(O(Y)\) bound per pair. There are \(O_\epsilon(Y^\epsilon)\) pairs: since \(a\ne b\), the difference of the tetrahedral singleton values is nonzero and
\[
 (c-d)(c^2+cd+d^2-1)=24(T(b)-T(a)).
\]
Each signed divisor \(c-d\) leaves a quadratic with at most two roots. This proves the uniform collision bound.

## A bank that attains the lower order

Take \(K=\lceil\sqrt{\log X}\rceil\) prime centers in the indicated interval, which contains many more than \(K\). The first moment of the multiplicity function \(\sum_a\mathbf1_{S_a}\) is \(\gg KX/\sqrt{\log X}\). Its second moment is \(O(KX/\sqrt{\log X}+K^2 X/\log X)=O(X)\), by the single-center upper bound and the collision estimate. Cauchy–Schwarz now gives \(|\bigcup_a S_a|\gg X\).

**Typed connection:** the right local sieve acts on two different norm quotients in one CRT progression. A worst-case bound for their shared bad primes would lose the sharp bank size; summing the marked shift \(A-B\) before applying that cost removes the loss.

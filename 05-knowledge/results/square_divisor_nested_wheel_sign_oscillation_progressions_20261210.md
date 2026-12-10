# Nested arithmetic wheels can drive the square-divisor sign share to both extremes

December 10, 2026. A lateral extension of [the square-root sign and prime-wheel calculation](square_root_divisor_sign_prime_wheel_tournaments_20261209.md). It keeps the signed squarefree divisor kernel but stops averaging all eligible roots together.

Fix an even squarefree modulus \(Q\), and a reduced class \(r\bmod Q\). Among roots \(m\le X\) with \(m\equiv r\bmod Q\), weight each proper divisor \(d\mid m^2\) by \(d\) and give it sign \(\chi_4(d)\) (all such \(d\) are odd). Put
\[
K_Q=\prod_{p\nmid Q}\frac{1+p^{-2}}{1-p^{-3}},\qquad
S_Q=\prod_{p\nmid Q}\frac{1+\chi_4(p)p^{-2}}{1-p^{-3}} .
\]
Then total proper weight and signed proper weight are, respectively,
\[
\frac{X^3}{3Q}(K_Q-1)+O(X^2\log(2X)),\qquad
\frac{X^3}{3Q}(S_Q-1)+O(X^2\log(2X)),
\]
uniformly in \(Q\) and \(r\). Thus the limiting negative share is **identical in every reduced progression of a fixed wheel**:
\[
\nu_Q=\frac{K_Q-S_Q}{2(K_Q-1)}.
\]
There is nevertheless one nested sequence \(2\mid Q_1\mid Q_2\mid\cdots\), even exhausting every prime, along which \(\nu_{Q_{2j}}\to0\) and \(\nu_{Q_{2j+1}}\to1\). The sign reversal can therefore happen infinitely often and with arbitrarily strong margins, even within the one nested reduced progression \(m\equiv1\bmod Q_j\). This concerns deliberately selected wheels; it says nothing about the ordinary sequence of consecutive primorials.

## Uniform progression calculation

Factor the squarefree kernel of \(d\) as \(a\), so \(d=ac^2\). Because \(d\mid m^2\), \(ac\mid m\), so write \(m=abc\) with \(b\ge1\). This is a bijection, and \(d=m^2\) is exactly \(a=b=1\). As \(m\equiv r\) is reduced, both \(a,b\) are coprime to \(Q\), and for any such pair \(c\) lies in one class modulo \(Q\), namely \(r(ab)^{-1}\). For \(Y\ge1\) and any residue \(c_0\),
\[
\sum_{c\le Y,\ c\equiv c_0\ (Q)}c^2=Y^3/(3Q)+O(Y^2),
\]
uniformly, by partial summation of the progression count \(t/Q+O(1)\). Insert \(Y=X/(ab)\), multiply by \(a\), with optional \(\chi_4(a)\); the errors sum to \(O(X^2\sum_{ab\le X}a^{-1}b^{-2})=O(X^2\log(2X))\). Extending the main sum past \(ab=X\) costs \(O(X^2/Q)\), since \(\sum_{ab>X}a^{-2}b^{-3}=O(1/X)\). The squarefree \(a\)-sum and the \(b\)-sum give exactly the two Euler products. Excluding \(a=b=1\) subtracts one from both coefficients. In particular the same law holds for a moving \(Q\) whenever \(Q\log(2X)=o(X(K_Q-1))\), in the sense that the observed share differs from \(\nu_Q\) by \(o(1)\).

## Why the shares can approach zero and one on one nested wheel

Let \(P\) be the smallest prime not dividing \(Q\), \(u=\sum_{p\nmid Q}p^{-2}\), and \(u_-=\sum_{p\nmid Q,\ p\equiv3\ (4)}p^{-2}\). Expand the absolutely convergent products:
\[
K_Q-1=u+O(u^2+u/P),\qquad
(K_Q-S_Q)/2=u_-+O(u^2+u/P).
\]
For example all \(p^{-3}\) cross-factors in the products sum to \(O(u/P)\), and all second or higher products of the \(p^{-2}\) contributions cost \(O(u^2)\). It follows that
\[
\nu_Q=\frac{u_-}{u}+O(u+P^{-1})\qquad(P\to\infty).
\]
At stage \(j\), first enlarge \(Q\) by all as-yet-unexcluded primes up to \(j\). The two residue classes of remaining odd primes are still infinite, and each has positive \(p^{-2}\) mass. To make the next share close to zero, adjoin finitely many remaining primes \(3\bmod4\) until their tail mass is less than \(j^{-1}\) times the unchanged \(1\bmod4\) mass. Reverse the roles on the next stage. Absolute convergence makes both operations possible after finitely many exclusions. The product bound proves convergence to the two claimed extremes. A gap of arbitrary size in this sign channel is therefore controlled by the arithmetic *conditioning of the roots*, not by a nonuniformity between the clean residue classes within a wheel.

As a small-scale example, starting with \(Q=2\), successively adjoining the batches \(\{3\},\{5\},\{7,11\},\{13\},\{19\},\{17\}\) alternates \(S_Q\) above and below one. The proof does not depend on this finite example and the infinite construction need not use batches of this size.

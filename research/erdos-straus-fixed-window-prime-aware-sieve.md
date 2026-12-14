# A fixed near-quarter Erdős–Straus window already covers almost all primes

For a **fixed** integer \(M\ge3\) put
\[
\kappa(M)=1+\sum_{\substack{3\le m\le M\\m\equiv3\bmod4}}\frac1{\varphi(m)}.
\]
The number of primes \(p\in[X,2X]\) which have no Erdős–Straus representation with smallest denominator \(x\) and \(0<4x-p\le M\) is \(O_M(X/(\log X)^{\kappa(M)})\). In particular \(M=3\) gives \(O(X/(\log X)^{3/2})\). For any fixed \(H>0\), a sufficiently large **constant** window (depending on \(H\), not on \(X\)) gives \(O_H(X/(\log X)^H)\). This is complementary to the [arbitrarily slowly growing-window bound](https://github.com/eliottcassidy2000/math/commit/201264c587b3f4a566c15c6ecf9c958aa90074aa), whose stronger varying saving does not cover a bounded window.

The new sieve ingredient at bounded width is to count the primality of the input as **one more forbidden residue per auxiliary prime**, rather than bound all integer survivors of the divisor tests. Its contribution is a full power of \(\log X\).

## Fixed-dimensional sieve

Primes \(p\equiv3\bmod4\) have the residual-1 solution. For \(p=1\bmod4\) and \(m=3\bmod4\) in the range, a prime \(q\) with \(q\mid(p+m)/4\) and \(q=-1\bmod m\) gives the [single-antipode certificate](https://github.com/eliottcassidy2000/math/commit/149465a8b9a3935fc96d4214045d24db0e34a24f). Across different \(m\), the forbidden residues \(-m\bmod q\) are distinct for \(q>M\). Also forbid \(0\bmod q\), distinct from all of those. This is legitimate for the desired primes as long as \(q<X\). Write \(\nu(q)\) for the number of forbidden residues; for \(q>M+2\),
\[
\nu(q)=1+\sum_{\substack{3\le m\le M\\m\equiv3\bmod4}}\mathbf 1_{q=-1\bmod m}.
\]
Omit smaller auxiliary primes. By the fixed-modulus reciprocal-prime theorem in progressions (e.g. [Montgomery–Vaughan, Chapter 11](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf)), the density product \(\prod_{q<z}(1-\nu(q)/q)\) is \(\asymp_M(\log z)^{-\kappa(M)}\). This follows by taking logarithms; the squared local errors are summable. The same uniform interval product estimate with a fixed constant holds for the dimension parameter \(\kappa(M)\).

In the progression \(p=1\bmod4\), for each squarefree \(d\) composed of the auxiliary primes the count of simultaneous forbidden roots is \(X\nu(d)/(4d)+O(\nu(d))\) with \(\nu(d)=\prod_{q\mid d}\nu(q)\), by CRT. Apply an upper-bound [fundamental lemma](https://ford126.web.illinois.edu/sieve2023.pdf) at level \(D=X^{1/4}\) and \(z=D^{1/s}\) for sufficiently large fixed \(s=s(M)\). The remainder sum is \(O(D^2)\), since \(\nu(d)\le d\); the usual bounded sieve weights suffice. The main term is \(O_M(X(\log z)^{-\kappa(M)})\), with \(\log z\asymp_M\log X\). Every failed prime in the window is among these survivors, proving the result. Finally \(\kappa(M)\to\infty\) even by \(1/\varphi(m)\ge1/m\), which gives the claimed fixed window for every desired \(H\).

## Exact condition for missing the residual-3 row

For \(p\equiv1\bmod4\), let \(x=(p+3)/4\) and \(p>3\). If \(p=2\bmod3\), then \(x=2\bmod3\), so \(x\) has a prime divisor \(2\bmod3\) and the row succeeds. If \(p=1\bmod3\), the row succeeds **if and only if** \(x\) has such a factor. One implication is the antipode certificate. Conversely, if all prime factors of \(x\) are \(1\bmod3\), the same is true of \(p\), so all divisors of \((px)^2\) are \(1\bmod3\). But the hyperbola equation requires a divisor equal to \(-px=2\bmod3\). The failed residual-3 row among \(p=1\bmod4\) is therefore precisely the set of primes \(p=4x-3>3\) for which \(x\) has only prime factors \(1\bmod3\). The upper bound above does not give their asymptotic size.

## Cellwise refinement and archive links

At any fixed \(M\), one can freeze \(r=p\bmod\operatorname{lcm}_{m\le M}(4,m)\) and use [all three legal targets](https://github.com/eliottcassidy2000/abstract-structures/commit/60485299b7c0749f3a6bb286ad95bcd56c323b81). On a unit cell replace \(1/\varphi(m)\) by \(\#\{-1,-r,-r^{-1}\bmod m\}/\varphi(m)\). The proof is identical on that cell. Distinct classes improve the exponent there, but the minimum over cells is unchanged because the all-one cell exists. The [A203069 collar wheel](a203069-collar-wheel-two-site-coverage.md) suggested pooling distinct residue exclusions in one fixed CRT register; the [ratio-bank Euler calculation](erdos-straus-rational-sieve-exact-euler-density.md) separates the contribution of the allowed AP from the mere count of rows; [the rare-prime packet sieve](https://github.com/eliottcassidy2000/math/commit/7088e12a747469da17549621d514c25f2b0da59f) similarly distinguishes which primes are tested from the integer pool being balanced. None of these analogies supplies a lower bound or all-prime theorem.

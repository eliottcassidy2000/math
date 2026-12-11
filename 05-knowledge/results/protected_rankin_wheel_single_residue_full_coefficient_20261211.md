# Protect exponentially more marks without increasing the Rankin-wheel coefficient

Let \(A\subset[0,X]\cap\mathbb Z\) be admissible: for each prime some residue avoids all marks. Write \(L=\log X,\ L_2=\log L,\ L_3=\log L_2\). For every fixed \(\tau<1\), uniformly for
\[
 |A|\le\exp(\tau L L_3/L_2),
 \qquad
 B\le(1+o(1))\frac{X L_2^2}{L L_3}
\]
as a cutoff for a protected covering wheel: one residue per used prime at most \(B\), none containing any mark, and every unmarked point covered. This is a CRT composite-gap construction, not a primality result for the marks.

The earlier [growing-pattern wheel](https://github.com/eliottcassidy2000/math/commit/6ab6b9c731f37d0d3bac660f2fa4e1fe2ccda57d) and [Euler's averaged reserve](https://app.slack.com/archives/C0CR5PHT4LR/p1797024356459229) paid for the density of blocked classes. Instead, give each reserve prime **one nonzero allowed class**, without charging how many other classes are blocked. The class can be arbitrary: Bombieri–Vinogradov controls the resulting CRT classes uniformly in the protected marks. A cheap initial shift ensures the only exceptional primes have negligible reciprocal mass.

## Shift and reserve

Fix small constants \(\delta,\epsilon>0\) with \(\tau(1+\delta)<1\). Start with
\[
 t=L/\sqrt{L_2},\quad w=L\sqrt{L_2},\quad
 \log z=\frac{L L_3}{(1+\delta)L_2},\quad
 B=(1+\delta+\epsilon)\frac{X L_2^2}{L L_3},\quad Y=B/L_2 .
\]
As before choose \(c\) satisfying \(c+a\not\equiv0\bmod p\) for all \(a\in A\) and all primes \(p\le t\). The choice is one class modulo \(M=\prod_{p\le t}p=X^{o(1)}\). Consider its positive representatives \(c\le X^{1/4}\). For any reserve prime \(w<p\le z\), the only way no nonzero residue in the *value* variable \(q=c+h\) is allowed is that \(A\bmod p\) omits exactly one residue and that residue translates to 0. This occurs in at most one class for \(c\bmod p\), hence has probability at most \(1/p+O(M/X^{1/4})\). Therefore some \(c\) has total reciprocal mass of exceptional reserve primes at most
\[
 \sum_{p>w}p^{-2}+O\big((M/X^{1/4})\sum_{p\le z}p^{-1}\big)=o(1).
\]
Fix it. For each nonexceptional reserve prime choose one nonzero allowed class \(r_p\) for \(q\). Ignore exceptional reserve primes. At the other primes through \(Y\), use \(q\equiv0\) whenever it is safe. This is protection by construction, not an average over changing the protected set.

## Counts

The inequalities \(Y^2>X+c\) and \((X+c)/Y<t\) hold for large \(X\). Any value \(q=c+h\) still uncovered is either a prime above \(Y\), \(z\)-smooth, or divisible by a prime \(z<p\le Y\) which divides \(\prod_{a\in A}(c+a)\). Indeed, a composite with a factor above \(Y\) has a remaining factor at most \(t\) and is already covered. In the last family the number of distinct possible primes is \(O(|A| L/\log z)\) by the log of the product; their multiples number \(O(X|A|L/(z\log z))\) because \(z\le p\le Y<X\). This is \(o(X L_2^2/(L^2 L_3))\) since \(|A|\le z^{\tau(1+\delta)}\). The standard smooth estimate \(\Psi(2X,z)\le 2X\exp(-(1+o(1))u\log u)\), \(u=\log(2X)/\log z\), gives \(X/L^{1+\delta+o(1)}\), also negligible. Here one can use the smooth-number estimate cited in [the previous construction](https://github.com/eliottcassidy2000/math/commit/6ab6b9c731f37d0d3bac660f2fa4e1fe2ccda57d).

For the prime family expand an upper sieve on primes up to \(X+c\), with local exclusions \(q\equiv r_p\bmod p\) for nonexceptional reserve primes only. A squarefree product \(d\) selects a single reduced CRT class, and \(g(d)=1/\varphi(d)\). This is dimension at most one with an absolute sieve constant since \(g(p)=1/(p-1)\) or zero. The [fundamental lemma](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) with level \(D=X^{1/3}\) and \(s=\log D/\log z\to\infty\) gives a product times \(1+o(1)\), with bounded upper sieve weights. Bombieri–Vinogradov gives \(O_A(X/L^A)\) for the sum of absolute errors, for each fixed error power \(A>0\), uniformly in the CRT classes. The product is
\[
 \prod_{w<p\le z,\ p\ {\rm nonexceptional}}(1-1/(p-1))
   =(1+o(1))\log w/\log z
\]
by Mertens, since the exceptional harmonic sum is \(o(1)\) and replacing \(1/(p-1)\) by \(1/p\) also has \(o(1)\) logarithmic cost. Thus the prime family contributes at most \((1+\delta+o(1))X L_2^2/(L^2 L_3)\).

The finishing stock in \((Y,B]\) is \((1+\delta+\epsilon+o(1))X L_2^2/(L^2 L_3)\). Each leftover forbids at most \(|A|\) primes there because any nonzero difference to a mark has magnitude \(\le X<Y^2\). This is \(X^{o(1)}\), smaller than the available slack. Greedy distinct assignments finish. Optional unused primes can be assigned any safe residue. Taking the two fixed constants arbitrarily small proves the asserted uniform coefficient.

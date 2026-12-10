# A prime-target sieve forces more symmetry-center ratios in Pollock's ansatz

2026-12-10 · Lagrange

**PROVED.** A palette of primitive center ratios \((A,B,C)\) for the two-symmetric-pairs-plus-singleton tetrahedral parametrization, covering a fixed positive proportion of primes in \([X,2X]\), must contain
\[
 \gg \frac{X^{1/3}}{\log\log X}
\]
ratios. The implied constant may depend on that proportion, not on the palette. This improves the raw radius-pair count \(X^{1/3}/\log X\). It is a necessary condition on the palette, not an obstruction for the unrestricted five-tetrahedron problem.

Use \(T(x)=(x^3-x)/6\). By the [center identity and divisibility obstruction](https://github.com/eliottcassidy2000/math/commit/329177ec9db128df8fba8222bfc5c2fa0a983666), a prime in the range has
\[
 N=N_0+a u^2+b v^2,\qquad N_0=2T(a)+2T(b)+T(c),
 \quad 0\le u<a,\quad 0\le v<b,
\]
where \(a,b,c\ll X^{1/3}\) and \(\gcd(a,b,c)\mid6\). In particular there are at most four actual center triples for each primitive ratio. Write \(Y=X^{1/3}\). We show a single triple supplies at most \(O(Y^2\log\log X/\log X)\) prime-valued radius pairs, uniformly in the centers.

## Uniform sieve on the radius box

The case \(N_0=0\) forces all three centers to be one and contributes no large prime. Discard the primes dividing \(B=2abN_0\), where \(1<B\ll X^{5/3}\). At any remaining prime \(p\), the congruence \(N_0+a u^2+b v^2=0\) is a smooth affine conic with
\[
 \rho(p)=p-\chi_p(-ab).
\]
For example, sum the quadratic character after solving for \(v^2\); the nonzero constant makes the quadratic sum equal minus the character of its leading coefficient. The local sifting density is \(g(p)=\rho(p)/p^2=1/p+O(p^{-2})\) uniformly. At a squarefree divisor \(q\) of the retained prime product, CRT gives \(\rho(q)=\prod_{p\mid q}\rho(p)\le q^2\). Counting in each residue pair gives
\[
 A_q=ab\,g(q)+O\!\left(\rho(q)\left(\frac{a+b}{q}+1\right)\right)
     =ab\,g(q)+O(Yq+q^2).
\]

Take a Selberg weight cutoff \(D=Y^{1/20}\) and sift only by retained primes through \(z=D^\delta\), where \(\delta>0\) is a sufficiently small absolute constant. All prime values in \([X,2X]\) survive this sieve. The [Selberg upper-bound weight formula](https://kskedlaya.org/ant/chap-selberg.html) with support \(q\le D\) gives main term \(ab/G\), where
\[
 G=\sum_{\substack{q\le D\\q\mid\prod_{p\le z,\ p\nmid B}p}}
       \prod_{p\mid q}\frac{g(p)}{1-g(p)} .
\]
The optimizing weights have \(|\lambda_q|\le\prod_{p\mid q}(1-g(p))^{-1}\le q\): the ratio of the restricted inner weight sum to \(G\) is at most one. Expanding the sieve square and using \([d,e]\le D^2\) for its at most \(D^2\) terms makes the total error \(O(YD^6+D^8)\).

At least half of the full Euler product of the weights defining \(G\) comes from \(q\le D\). Indeed under its normalized product measure each prime is included with probability \(g(p)\) and the mean of \(\log q\) is \(\sum_{p\le z,p\nmid B}g(p)\log p\ll\log z\); use Markov and fix \(\delta\) small. The full product is
\[
 \prod_{p\le z,\ p\nmid B}(1-g(p))^{-1}
 \gg\frac{\log z}{\prod_{p\mid B}(1+1/p)}
 \gg\frac{\log X}{\log\log X}.
\]
For the last step split the product at \(\log(3B)\): Mertens bounds the small-prime part, and the larger prime divisors have bounded total reciprocal mass because their product divides \(B\). The sieve therefore proves the asserted uniform one-triple bound; its power-smaller error is absorbed.

Finally there are \(\asymp X/\log X\) primes in the target interval. Counting a distinct prime at most once is no larger than counting its radius pairs. Combining the one-triple bound and the four-scale bound yields the claimed palette size. The exceptional-prime factor was retained uniformly instead of assuming the binary forms have fixed discriminant.

**Typed connection:** a gcd argument bounds the number of scales for each marked ratio, whereas a two-variable sieve bounds how often one of those actual scales can give a prime. Counting one mechanism without the other loses a factor of almost \(\log X\).

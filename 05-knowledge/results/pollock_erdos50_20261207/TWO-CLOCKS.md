# Pollock five-slot construction: one clock is thin, two clocks give positive density

Let \(F(x)=(x^3-x)/6=T(x-1)\), \(O(x)=(2x^3+x)/3\), and let \(P\) denote either \(F\) or \(O\) in this note (not the square pyramids). Take symmetric pairs on positive integer centers. For \(x,y<q\),
\[
P(q+x)+P(q-x)+P(q+y)+P(q-y)+P(\ell)
=4P(q)+P(\ell)+c q(x^2+y^2),
\quad c=1\ (F),\ 4\ (O).
\]
The tetrahedral indices are one less than the displayed arguments; zero summands are allowed. For the lower bounds all four paired arguments can be made greater than one by using \(x^2+y^2\le q^2/4\) and \(q\ge4\). The point is to compare height clocks while holding the quadratic repair form fixed.

## 1. One sparse clock has sharp order \(X/\sqrt{\log X}\)

More generally let the two centers be \(Aq,Bq\), with \((A,B)\) in a fixed finite set of positive integer pairs, \(q\) in a set having \(O(1)\) elements per dyadic interval, and \(0\le x<Aq,\ 0\le y<Bq\). The cubic identity now leaves \(A x^2+B y^2\) multiplied by \(cq\). To have total at most \(X\) requires \(q=O(X^{1/3})\), and the fifth argument has \(O(X^{1/3})\) possibilities. The number of *distinct* correction values for each \(q\) is \(O(q^2/\sqrt{\log(2q)})\) by the positive binary quadratic form count of [Bernays; see Blomer–Granville](https://dms.umontreal.ca/~andrew/PDF/quadraticforms1.pdf). Summing the geometric height intervals gives \(O(X/\sqrt{\log X})\). In this argument, the number of representations of each residual is irrelevant.

This is sharp for \(A=B=1\) and \(q=2^a\). Set \(P(\ell)=U(u)\), where \(U(u)=F(6u)=36u^3-u\) or \(U(u)=O(3u)=18u^3+u\). Both polynomials permute \(\mathbb Z/2^a3^b\): they are linear with unit slope mod 2 and mod 3, with unit derivative. As \(1\le u\le q\), the \(q\) baselines \(4P(q)+U(u)\) have distinct residues mod \(q\). Inside each residue the sums of two squares up to \(q^2/4\) give \(\gg q^2/\sqrt{\log q}\) distinct allowed targets. Take a power of 2 comparable to a small constant times \(X^{1/3}\), so all constructed targets are at most \(X\). Crucially, this fixed construction realizes **all residues mod every power of 2** even though its exact spectrum has density zero.

## 2. Two clocks recover positive lower density

**Theorem.** Allow \(q=2^a3^b\) in the equal-center construction, and keep the same \(U\). The resulting five-summand family has positive lower natural density for each of \(F,O\). This does not assert density one or a universal selector.

We prove a uniform overlap bound for suitable distinct \(q,r\in[T,2T]\). Put
\[
H_q(u)=4P(q)+U(u),\quad 1\le u\le q;\qquad
\mathcal A_q=\{H_q(u)+cq m: m=x^2+y^2\le q^2/4\}.
\]
All sets lie in \([1,C_0T^3]\) for an absolute \(C_0\), and each has size \(\gg T^3/\sqrt{\log T}\), as above. Let \(g=(q,r), L=[q,r]\). The compatible baselines \(H_q(u)\equiv H_r(v)\pmod g\) give exactly \(L\) pairs \((u,v)\), one for each class \(N_0\bmod L\). Indeed for fixed \(u\) the admissible \(v\)'s form one residue class modulo \(g\), of size \(M=r/g\). Write \(D=H_q(u)-H_r(v)\). Assume \(M\ge \exp(C_1\log\log T\log\log\log T)\), interchanging \(q,r\) if needed. Then
\[
|\mathcal A_q\cap\mathcal A_r|\ll T^3/\log T.
\]

### Sieve a single residue pair

On the progression \(N=N_0+Lw\), both \((N-H_q(u))/q\) and \((N-H_r(v))/r\) must be sums of two squares (multiplying one by \(c=4\) still gives such a sum). For \(p\equiv3\bmod4,\ p>3\), exclude residues of \(w\bmod p^2\) where either linear form has exact valuation 1. The slopes \(L/q,L/r\) are units. The proportion excluded is \(2(p-1)/p^2\) unless \(p\mid D\), because the two roots mod \(p\) coincide exactly when \(p\mid D\).

Here are details of the uniform sieve estimate. The progression segment has length \(B=O(T^3/L+1)\). Apply the general [Selberg upper-bound sieve, Theorem 30](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) with level parameter \(R=T^{1/16}\) and sieve primes up to \(z=R^{1/K}\) for a large fixed \(K\). For squarefree \(d\le R^2\) the CRT error is at most \(2^{\omega(d)}d\le d^2\), since every local forbidden set has at most \(2p\) residues mod \(p^2\). The sieve error, including the divisor weights, is \(O(R^{10})\), using \(\tau_3(d)\le d^2\). In the Selberg denominator, the full Euler product on these primes is \(\prod_{p\le z}(1-\rho(p))^{-1}\), with \(\rho\) the forbidden proportion. At least half this product lies on \(d\le R\): under its normalized divisor weights the mean of \(\log d\) is \(\sum \rho(p)\log p\ll\log z<\tfrac12\log R\) by choice of \(K\). Mertens in the progression \(3\bmod4\) gives the resulting upper bound
\[
\ll \frac{B}{\log T}\prod_{p\mid D,\ p>3}(1+C_2/p)+T^{5/8}
\qquad(D\ne0).
\]
Only a uniform upper bound on collisions is needed, not a two-linear-form asymptotic.

### Average the correction instead of paying its worst case

The part of the correction from primes \(p>\log T\) is bounded uniformly: \(0<|D|\ll T^3\) has \(O(\log T/\log\log T)\) such prime factors. Expand the remaining product as \(\sum_{d\mid D} C_2^{\omega(d)}/d\) over squarefree products of primes \(3<p\le\log T\). For fixed \(u\), the \(M\) choices of \(v\) form an arithmetic progression of step \(g\). For \(d\le M\) the fraction satisfying \(d\mid D\) is at most \(2\cdot3^{\omega(d)}/d\): the progression step and the leading coefficient of \(U\) are units at each \(p\mid d\), and the cubic gives at most three roots. Summing the resulting \((3C_2)^{\omega(d)}/d^2\) costs a constant. For \(d>M\), take \(\eta=1/\log\log T\); the total contribution, uniformly in a nonzero \(D\), is bounded by
\[
M^{-\eta}\prod_{3<p\le\log T}(1+ e C_2/p)\ll 1
\]
if \(C_1\) is large enough. The restriction \(D\ne0\) may be dropped in the small-divisor average because only nonnegative weights are added. The zero-offset pairs have separate negligible cost. Because \(q\ne r\), they satisfy \(U(u)-U(v)=4(P(r)-P(q))\ne0\). The nonzero difference \(u-v\) divides the right side. For each signed divisor the resulting quadratic in \(v\) has at most two roots. There are \(O_\epsilon(T^\epsilon)\) such pairs, after rescaling the divisor-bound exponent, and \(O(T^3/L+1)\) landings per pair. Summing all pair bounds yields \(O(T^3/\log T)\); the sieve error \(O(LT^{5/8})\) is smaller since \(L\le4T^2\).

### Choose the clock bank and spend that bound

Choose \(b\) between \(0\) and \(\lfloor(\log_3 T)/2\rfloor\), spaced by \(\lceil C_1\log\log T\log\log\log T/\log3\rceil\). For each \(b\) choose the unique \(a\) with \(q=2^a3^b\in[T,2T)\). Distinct exponents \(b\) have \(r/(q,r)\ge3^{|b-b'|}\) when \(r\) is the one with the larger \(b\). The bank size \(J\gg \log T/(\log\log T\log\log\log T)\) is larger than \(\sqrt{\log T}\). If \(m(N)=\sum_q1_{\mathcal A_q}(N)\), we have
\[
\sum_N m(N)\gg JT^3/\sqrt{\log T},\qquad
\sum_N m(N)^2\ll JT^3/\sqrt{\log T}+J^2T^3/\log T
\]
by the matching diagonal upper bound from the one-clock argument and the collision estimate. Cauchy–Schwarz gives \(|\bigcup_q\mathcal A_q|\gg T^3\), proving the claimed lower density by taking \(T\) a small fixed constant times \(X^{1/3}\).

## Transfer principle and boundary

Brady's seven-term method changes the residual from binary to ternary with one extra symmetric pair. The two-clock method instead keeps binary arithmetic and changes the number of genuinely different absolute centers at a given height. The gain occurs because the new centers create a sufficiently large family of residue channels with controllable *pairwise landings*. It is not a proof that additional residue classes alone provide coverage, and the second moment cannot exclude even an infinite exceptional set. For a tournament analogue, one would need both an actual change of center and a physical correction operator; neither is supplied by this figurate calculation.

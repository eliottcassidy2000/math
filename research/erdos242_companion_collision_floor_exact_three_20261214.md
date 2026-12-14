# The colliding companion has a forced floor of three decompositions

This treats a collision left out of [Euler's exact-count minus-phase bank](https://github.com/eliottcassidy2000/abstract-structures/commit/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4), using the [companion residual](https://github.com/eliottcassidy2000/math/commit/9f4db27475fe9ca68619d37bd6981de325281d19). The conclusion is about one fixed first denominator, not the least successful row or a solution of [Erdős #242](https://www.erdosproblems.com/242).

Let r≡3 mod 4 be prime, put m=2r+1, and let prime P>m satisfy P≡1 mod 840 and P≡−1 modulo both r and m. At the *companion* denominator \(X=(P+m)/4\) there are always at least **three** distinct unordered decompositions. The bound is attained unconditionally at \(r=491,m=983,P=19032938401\). For every sufficiently large prime \(r\equiv3\bmod8,\ r\equiv2\bmod3,\ r\equiv1\bmod35\), Dickson gives infinitely many P attaining precisely three on these two marked minus phases. More general exact counts are given below.

## Unconditional floor

Write \(N=PX\). Every divisor \(D\mid N^2\) with \(D/N\equiv-1\pmod m\) gives the pair \((N+D)/m,(N+N^2/D)/m\), and inversion pairs the two orderings. Since \(4X=P+m\), the input phases force \(2r\mid X\). They also force \(r\equiv2\pmod3\): if \(r\equiv1\pmod3\), then \(3\mid m\), contradicting \(P\equiv1\pmod3\) and \(P\equiv-1\pmod m\); \(r=3\) is impossible since \(P\equiv-1\pmod r\). Consequently \(3\mid X\).

The three normalized ratios are
\[
P,\qquad 2r,\qquad X/r^2.
\]
They are all \(-1\bmod m\): the third uses \(X\equiv-1/4\) and \(r^2\equiv1/4\). Each is admissible in the divisor square; for the third, if \(v_r(X)=c\ge1\), the centered exponent is \(c-2\in[-c,c]\). The three choices and their inverses are distinct: the second has only factors 2 and r, the third has a factor 3, and the first a factor P, which neither of the others has. No inversion fixes an eligible divisor since \(m>2\).

## Exact evaluation and sharpness

Assume \(m>145\) and the exact factorization \(X=6r\lambda^e q^a T\), with distinct primes \(r,\lambda,q,T,P,2,3\), \(\lambda\equiv-1\), \(q\equiv1\pmod m\), omitting optional factors with zero exponents. Then the full count is
\[
(2a+1)\begin{cases}
(15e+6)/2,& e\ \text{even},\\
(15e+7)/2,& e\ \text{odd}.
\end{cases}
\]
Indeed \(T\equiv(-1)^e/12\pmod m\). Write the centered exponents on \(P,2,r,3,T\) as \(x,u,v,w,z\in\{-1,0,1\}\) and on \(\lambda\) as \(y\in[-e,e]\). The quotient congruence requires
\[
2^{u-v-2z}3^{w-z}(-1)^{x+v+y+ez}=-1.
\]
The bounded powers can equal ±1 modulo m only when their two exponents vanish (after clearing denominators the obstructing integers have magnitude at most \(2^4 3^2+1\)). Hence \(u-v=2z,\ w=z\). For \(z=0\), there are three choices \(u=v\). If \(A_0,A_1\) are the even and odd parity counts of \(x+y\), these contribute \(2A_0+A_1\). At \(z=\pm1\), the only choices have \(v\) odd, so contribute \(2A_{e\bmod2}\). Inversion divides by two and the optional q coordinate independently multiplies by \(2a+1\). At \(e=a=0\) this is 3.

The printed witness has \(X=4758234846=6\cdot491\cdot1615151\). Trial division to the integer square root verifies the three relevant primes. The three unordered pairs for the other two denominators are
\[
(92129390362327524,\ 1753493011687862835278849124),\quad
(92223208473940653,\ 90563190721409721246),\quad
(92134058190470369,\ 1818457224689161795854).
\]
They can also be read from the three normalized ratios directly.

## Infinitude conditional on Dickson

Fix r in the stated classes, large enough that \(m>145\). Then m is coprime to 840 (because \(r\equiv2\bmod3\) and \(r\equiv1\bmod5,7\)). Impose \(P\equiv-1\pmod m,\ P\equiv1\pmod{1680}\). This makes \(v_2(X)=1\) since \(m\equiv7\bmod16\). At 3 and r impose the next digit of \(P+m\) so each valuation is exactly one, compatibly with \(P\equiv1\bmod3\) and \(P\equiv-1\bmod r\). At optional \(\lambda,q\) select private primes in their listed classes, disjoint from all frozen primes, and impose exact valuations \(e,a\). CRT gives one arithmetic progression on which \(P\) and \(T=(P+m)/(24r\lambda^e q^a)\) are integer linear forms. Choose the step with one extra factor of every frozen prime so both normalized forms are units there. At factors of m, \(P\equiv-1\) and the cofactor numerator also reduces to −1; at 5,7 it reduces to 4. All remaining primes are larger than two and exclude at most two parameters. The pair of forms is therefore admissible. Dickson gives infinitely many such P,T prime and all the displayed companion counts. The next paragraph includes that forced coordinate and gives simultaneous independent programming.

## Independently prescribing the base row and its collision companion

In the same r progression, the base row \(X_0=(P+r)/4\) can simultaneously have exact factorization \(3\mu^f s^b U\), with its own private primes \(\mu\equiv-1\bmod r,\ s\equiv1\bmod r\). Its normalized \(U\) has residue \((-1)^{f+1}/12\bmod r\). Consequently the two small-prime normalized powers 2 and 3 impose \(z=0\) and the centered exponent of 3 equal to zero, because any nonzero exponents in this small box give a nonzero congruence obstruction of size at most \(2^2 3^2+1<r\). The surviving equation is \(x+y\) odd, with \(x\in\{-1,0,1\}\) and \(y\in[-f,f]\). Thus the base count is
\[
(2b+1)\begin{cases}(3f+2)/2& f\ \text{even},\\(3f+1)/2& f\ \text{odd}.\end{cases}
\]
It can be any positive integer: realize the 2-primary part by the core, which runs through all positive integers not divisible by three, and the remaining odd factor by \(2b+1\).

The simultaneous CRT requires exact \(v_3(X_0)=v_3(X)=1\); on the three possible digits \(P\bmod9\) consistent with \(P\equiv1\bmod3\), at most two digits are forbidden. The base row is odd while the companion has exact \(v_2=1\). The base numerator is a unit at r, and at all factors of m it is coprime because \(\gcd(r-1,2r+1)=1\) for \(r\equiv2\bmod3\). Unit conditions at 5 and 7 are automatic. The optional private primes for either row are chosen larger than \(r+1\), so dividing one numerator cannot make them divide the other; use a separate extra digit for each normalized unit condition. Thus \(P,U,T\) are three admissible linear forms, as every unfrozen prime exceeds three. Under Dickson the base count can be any positive integer independently of the companion counts in the displayed family, including its sharp minimum three. This is a large-port counterpart to the small [11-to-23 collision calculation](https://github.com/eliottcassidy2000/math/commit/04edb03cbae05e4ba88de0a349183ecb9b4f0b2b); we make no claim that the companion family exhausts every possible count.

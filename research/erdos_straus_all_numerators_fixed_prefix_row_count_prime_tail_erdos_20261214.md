# Erdős–Straus: attainable fixed-prefix rows and their prime tail for every numerator

Fix \(m\ge4\). Use \(D_Y=mY-1\), \(L_m(Y)=\operatorname{lcm}_{v\le Y}(mv-1)\), and use the specific \(+1\) prefix
\[
 p\equiv1\pmod{mL_m(Y-1)}
\]
to prevent all earlier Type II rows. Write \(S_m(K)\) for the number of attainable first-row indices \(Y\le K\) **with this prefix**, and
\[
 A_m=\frac{m}{\phi(m)}\sum_{\substack{1\le s<m\\(s,m)=1}}\frac1s.
\]
Then
\[
 S_m(K)=(A_m+o(1))\frac{K}{\log K}.
\]
In every cofactor lane \(D_Y=sq\), \(q>m\) prime and \(q\equiv-s^{-1}\bmod m\), all but \(O_{m,s}(X/(\log X)^{1+1/\phi(s)})\) of the candidates \(q\le X\) work (for \(s=1\) there are no exceptions).

The primes whose first hit is at a row \(Y\ge K\) **and** obey that row's fixed prefix form a set of relative prime density \(T_m(K)\), with
\[
 \log T_m(K)=-(A_m+o(1))K.
\]
Thus the same constant that prices the [complete prefix lcm](https://github.com/eliottcassidy2000/math/blob/3b99c9b7b035eb3e504d85c860bd09127450eb78/research/erdos_straus_exact_logarithmic_first_type_ii_rows_20261214.md) governs both the attainable-row count and the log-density of these deep hits. It is not a tail law for unrestricted first hits, and does not solve [Erdős–Straus](https://conjectures.io/problems/erdos242-erdos-242).

## 1. Use one factor of Y to open almost every fresh-prime lane

The [primitive-ratio prefix test](https://github.com/eliottcassidy2000/math/blob/0191ca1f7f286796a9986468f8137414cb89bddb/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md) says there must be coprime \(a,c\ge1\) with \(ac\mid Y\) and \(\gcd(D_Y,L_m(Y-1))\mid a+c\). This also suffices when \(Y\) is attainable: the terminal congruence \(a+pc\equiv0\bmod D_Y\) and the prefix have a compatible reduced CRT class, because \(a,c\) are coprime to \(D_Y\), and the prefix already supplies the required residue on the overlap. All sufficiently large primes in that class give the exact first row by the terminal fraction identity; finite small cases do not affect the density.

For \(D_Y=sq\) in the indicated progression, \(s\) is the least positive multiplier of \(q\) in the row-modulus class, so \(q\) is fresh. Every prime power in \(s\) is already covered individually (even the full \(s\) appears in a prior modulus at most \(ms<sq\)). Thus the overlap is exactly \(s\). For \(s=1\) take \(a=c=1\). For \(s>1\), it suffices that \(Y\) have some prime divisor \(\ell\equiv-1\bmod s\), since \(a=1,c=\ell\) passes the test.

An incompatible \(q\) lacks such a divisor of \((sq+1)/m\). In the progression \(q\equiv-s^{-1}\bmod m\), sieve primes \(\ell\) not dividing \(ms\) and larger than 2. Forbid \(q\equiv0\bmod\ell\) at all of them, and additionally \(q\equiv-s^{-1}\bmod\ell\) when \(\ell\equiv-1\bmod s\). The two forbidden classes are distinct. The prime candidates \(q\) below the sifting limit may be restored using the trivial count. CRT gives \(\nu(d)\) excluded classes modulo squarefree \(d\), with remainder \(O_m(\nu(d))\) and \(\nu(\ell)\le2\). The Euler product has dimension \(1+1/\phi(s)\) by the fixed-progression prime theorem and Mertens, since the extra classes come in one reduced class modulo \(s\). The [upper-bound fundamental lemma](https://www.cambridge.org/core/books/abs/higherdimensional-sieve-method/fundamental-lemma/ADA0817360576D0B04B600E5A64DBE33) with a fixed sufficiently small sifting exponent and level \(X^{1/5}\) gives the stated bound; the summed CRT remainders are \(O(X^{1/5}\log X)\). This is the [numerator-four sieve](https://github.com/eliottcassidy2000/math/blob/319d400bf4be8706c3430c9909439661bbc04080/research/erdos_straus_full_prefix_complete_m4_and_density_20261214.md) with the cofactor's full residue class retained.

## 2. Fresh higher powers do not affect the leading count

If \(D_Y\mid L_m(Y-1)\), no row can work: positivity gives \(a+c\le ac+1\le Y+1<D_Y\). Thus an attainable terminal has a fresh prime power \(q^e\). Its multiplier \(s=D_Y/q^e\) must be the least positive multiplier in the row progression, hence \(1\le s<m\) and \((s,m)=1\). With \(e\ge2\), the total number of such \(D_Y\le mK\), successful or not, is \(O_m(\sqrt K\log(2K))\) by counting possible prime bases through \(\sqrt{mK}\) and their exponents. The [complete Lucas square lane](https://github.com/eliottcassidy2000/math/blob/8568168a06ab1c20cd2e3edf8fb7637ccd780aa2/research/erdos_straus_fresh_square_complete_lucas_descent_20261214.md) is far thinner, but not needed for the leading term.

For \(e=1\) and \(q>m\) there is a unique prime base in the displayed factorization; the finitely many \(q\le m\) add \(O_m(1)\) here. Thus sum the prime theorem in the \(\phi(m)\) lane progressions, each with upper endpoint \((mK-1)/s\), and subtract the sieve exceptions. This proves the stated \(S_m(K)\).

## 3. The exponential tail on input primes

For fixed \(K\) and \(R>K\), keep only first rows \(K\le Y<R\) in the tail definition. These are disjoint up to at most finitely many small primes, and their counts are finite unions of progressions; each has relative prime density. The omitted part, all \(Y\ge R\), lies in the single prefix class \(1\bmod mL_m(R-1)\). Its upper relative prime density is at most \(1/\phi(mL_m(R-1))\to0\). This proves existence of \(T_m(K)\) without interchanging infinitely many individual prime asymptotics.

The same single-class bound at \(R=K\) yields \(\log T_m(K)\le-(A_m+o(1))K\). Here use \(\log\phi(N)=\log N+o(\log N)\) and \(\log L_m(K-1)=(A_m+o(1))K\). Conversely for every fixed \(\eta>0\), the row-count asymptotic gives an attainable \(Y\in[K,(1+\eta)K]\) for all sufficiently large \(K\). One reduced terminal class has modulus \(m\operatorname{lcm}(L_m(Y-1),D_Y)\le mD_Y L_m(Y-1)\) and therefore density at least the reciprocal of that modulus. Taking logs, dividing by \(K\), and then letting \(\eta\downarrow0\) gives the lower rate.

There is also a finite-input version: for \(K=K(X)\to\infty\), \(K\le C\log\log X\) with fixed \(C\), the fraction of primes through \(X\) in the same tail has logarithm \(-(A_m+o(1))K\). Apply [Siegel–Walfisz](https://www.impan.pl/shop/en/publication/transaction/download/product/92171) to the upper prefix and the single chosen lower terminal class: both moduli are powers of \(\log X\) with fixed bounded exponent; the relative errors are uniformly negligible. Any exceptions from the terminal formula at bounded \(p\) may be avoided entirely by restricting the lower-bound prime count to \([X/2,X]\), which changes the logarithm by \(O(1)\).

The [fixed-fiber ledger atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) separates excluding an actual row fiber from counting its possible labels. Both parts matter: lane sieving counts attainable terminal fibers, while the exponential law prices the explicit avoidance class that precedes one.

# Erdős #51: unbounded inverse ratios need widespread high odd valuations

**Proved, unconditional obstruction.** On totients with squarefree odd part, \(n/\varphi(n)\) is bounded by an absolute constant for **every** inverse, not just the least inverse. More generally the bound is uniform if odd prime exponents have any fixed polynomial envelope in the prime, even allowing exceptions with uniformly bounded reciprocal mass. This restricts a potential affirmative answer to [Erdős #51](https://conjectures.io/problems/erdos51-erdos-51), not a resolution.

In fact, fix \(A\ge1\), \(C>0\), \(D<\infty\). Let \(a=\varphi(n)\). It is enough that there exist a set \(E=E_a\) of odd primes with \(\sum_{\ell\in E}1/\ell\le D\) and the cumulative capacity bound
\[
 V_a(y;E):=\sum_{\substack{3\le\ell\le y\\\ell\ {\rm prime},\ \ell\notin E}}v_\ell(a)
 \le \exp\!\big(C(\log(2y))^A\big)\qquad(y\ge2).
 \tag{1}
\]
Then \(n/a\ll_{A,C,D}1\). In particular, in **any** sequence of totients with least-inverse ratio tending to infinity, for every fixed \(A\ge1\) and \(C_0>0\) one must have
\[
 \sum_{\substack{\ell\ge3\ {\rm prime}\\v_\ell(a)>\exp(C_0(\log\ell)^A)}}\frac1\ell\longrightarrow\infty.
 \tag{2}
\]
This differs from bounding the number of prime factors by \(\Omega(a_{\rm odd})\), as in the [fixed-odd-part reduction](erdos51_fixed_odd_part_channels_20261210.md): (1) permits arbitrarily many distinct small supply primes and allows large exponents at sparse exceptional primes.

## Prime factors consume capacity or survive a second sieve

For every odd prime \(\ell\),
\[
 \#\{p:p\text{ prime},\ p\mid n,\ p\equiv1\bmod\ell\}\le v_\ell(a),
\]
because \(\prod_{p\mid n}(p-1)\mid\varphi(n)\). Thus at most \(V_a(y;E)\) prime factors of \(n\) can have even one nonexceptional odd divisor \(\ell\le y\) of \(p-1\). The rest are simultaneously primes and have no such divisor of their predecessor. Uniformly for \(2\le y\le x^\delta\), with one absolute \(\delta>0\), this remaining prime count is
\[
 \ll_D \frac{x}{\log x\,\log(2y)}.
 \tag{3}
\]
The exceptional set itself can vary with \(a\) and \(x\); only the reciprocal bound is used.

Here is a proof of (3) with both sieve scales explicit. Take \(R=\lfloor x^{1/20}\rfloor\), \(z=R^\eta\) for a sufficiently small absolute \(\eta>0\), and \(\delta=\eta/40\); small \(x\) can be absorbed in the constant. For each odd prime \(\ell\le z\), forbid residue 0, also forbidding residue 1 if \(\ell\le y\) and \(\ell\notin E\). Write \(\nu(\ell)=1\) or 2 for the number forbidden, \(g(\ell)=\nu(\ell)/\ell\), \(h(\ell)=g(\ell)/(1-g(\ell))\), and extend multiplicatively on squarefree products of these primes. For these products \(d\), let \(I_d(m)\) indicate that \(m\) lies in a forbidden residue at *every* prime dividing \(d\). By CRT, \(\sum_{m\le x}I_d(m)=xg(d)+O(\nu(d))\). For \(m\) surviving the sieve, \(\sum_{d\le R}\lambda_d I_d(m)=1\) for any weights with \(\lambda_1=1\). Squaring and summing therefore gives an upper bound, with main quadratic form \(\sum_{d,e}\lambda_d\lambda_e g([d,e])\).

For completeness, write \(Y_r=\sum_{r\mid d,\ d\le R}\lambda_d g(d)\). The quadratic form is \(\sum_{r\le R}Y_r^2/h(r)\), since \(1/g(\gcd(d,e))=\sum_{r\mid\gcd(d,e)}1/h(r)\). The constraint is \(\sum_r\mu(r)Y_r=1\). Taking \(Y_r=\mu(r)h(r)/G\), \(G=\sum_{r\le R}h(r)\), gives main term \(x/G\). Inversion yields \(|\lambda_d|\le h(d)/g(d)\le d\). The total rounding error is at most a constant times \(R^6\), since \(\nu([d,e])\le\nu(d)\nu(e)\) and \(\nu(d)\le d\).

To lower-bound \(G\), normalize the full product of the \(1+h(\ell)\) to a probability law on squarefree products. Prime \(\ell\) is included independently with probability \(g(\ell)\le2/\ell\). Thus the expected log of the product is \(\ll\log z\), using \(\sum_{\ell\le z}(\log\ell)/\ell\ll\log(2z)\) (Chebyshev's bound and partial summation). Choosing \(\eta\) small ensures at least half the product weight lies at products \(d\le R\). Therefore
\[
 G\gg\prod_{3\le\ell\le z}(1-1/\ell)^{-1}
 \prod_{\substack{3\le\ell\le y\\\ell\notin E}}
       (1-1/(\ell-1))^{-1}
 \gg_D \log z\,\log(2y).
\]
Products here run over primes. Each full reciprocal Euler product bounds the truncated harmonic sum below (prime 2 omitted costs at most a factor of two); omitting \(E\) costs at most \(\exp(2D)\). The \(R^6\) error and the at most \(z\) primes not surviving because they are themselves at most \(z\) are negligible for (3). No asymptotic in short prime progressions is used.

## Sum the reciprocal price

Choose \(y=\exp(c(\log x)^{1/A})\) with \(c=c(A,C,\delta)>0\) sufficiently small. For large \(x\), \(y\le x^\delta\) and (1) gives \(V_a(y;E)\le x^{1/4}\). Combining capacity and sieve, for every such \(a,n\) the number of distinct prime factors of \(n\) at most \(x\) is
\[
 O_{A,C,D}\left(x^{1/4}+
        \frac{x}{(\log x)^{1+1/A}}\right).
\]
Partial summation now bounds \(\sum_{p\mid n}1/p\) uniformly, since the corresponding tail integral is bounded by a convergent integral of \(1/[x(\log x)^{1+1/A}]\). Finally
\[
 \log(n/a)=\sum_{p\mid n}-\log(1-1/p)\le \sum_{p\mid n}2/p .
\]
Squarefree or uniformly power-free odd parts satisfy (1) with \(E=\varnothing\). To obtain (2), if the indicated reciprocal mass stayed bounded along a subsequence, put just those primes in \(E\) along the subsequence. The pointwise bound on the other exponents gives (1) with a modified \(C\), because there are at most \(y\) terms and \(A\ge1\). The uniform conclusion contradicts an unbounded least-inverse ratio along that subsequence. The obstruction does not produce a suitable totient sequence.

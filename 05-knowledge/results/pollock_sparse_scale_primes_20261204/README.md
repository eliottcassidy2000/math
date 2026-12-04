# Pollock scale primes: subpolynomial exceptions and a quadratic-log search

This is a follow-up to the [movable dyadic prime selector](../pollock_movable_dyadic_prime_20261204/README.md). We use its two inner windows: \([A,B]=[75000,78000]\) for \(N\equiv0,\pm1\bmod5\), and \([88000,92000]\) for \(N\equiv\pm2\bmod5\). The required scale residue \(t\) is 2 for \(N\equiv0,1,2\bmod5\) and 3 for \(N\equiv3,4\bmod5\). Put \(F=2+243N^2\), \(D=-F\); the discriminant of \(2u^3+u-3N\) is \(4D\).

For \(p>5\) the nonsquare test \((D/p)=-1\) gives exactly one simple root (the odd permutation on three roots is a transposition). The zero test can also be accepted: a repeated root cannot be triple, since the second derivative is \(12u\) and the first derivative at \(u=0\) is 1. The other root is simple and rational modulo \(p\). Simple roots lift, and the existing two-port construction uses any such root. This change makes the search strictly more permissive without changing the geometric bounds.

## Unconditionally: almost all targets have many choices

In a block \([Y,1.01Y]\), treat one target residue at a time. Fix \(k\in\{0,1,2,3\}\) with \(2^k\equiv t\bmod5\). Every \(p\equiv1\bmod40\) in
\[
 J=\big((1.01Y/B)^{1/3}2^{-k},\ (Y/A)^{1/3}2^{-k}\big]
\]
gives \(T=2^kp\equiv t\bmod5\) and \(A\le N/T^3<B\) throughout the block. The ratio of the endpoints exceeds 1.008. The fixed-modulus prime number theorem gives \(P=\#\{p\}\gg Y^{1/3}/\log Y\).

Write \(F=d s^2\) with \(d\) positive squarefree and \(m\) its odd part. Away from \(p\mid F\), reciprocity and \(p\equiv1\bmod8\) give \((D/p)=(p/m)\). There are only \(O(1)\) such excluded primes in the window. Let \(\mathcal S\) be all products of six distinct candidate primes: each product is odd squarefree, all are distinct, and \(|\mathcal S|=\binom P6\asymp P^6\); they lie below \(C Y^2\). For a target missed by the strict test, \(\sum_{n\in\mathcal S}(n/m)\ge |\mathcal S|/2\) for large \(Y\). Indeed all products using only unexcluded primes give 1 and the remainder is \(O(P^5)\). The enlarged test only reduces the missed set.

[Heath-Brown's quadratic large sieve, Theorem 1](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/72/3/108575/a-mean-value-estimate-for-real-character-sums) bounds the sum of the squared character sums over odd squarefree \(m\ll Y^2\) by \(O_\eta(Y^{2+4\eta}|\mathcal S|)\). Thus only \(O_\eta(Y^{4\eta}(\log Y)^6)\) values of \(m\) can occur for missed targets.

The conversion from kernels to targets costs no power of \(Y\). If \(N_1<N_2\le2N_1\) give the same \(d\), then
\[
0<s_1 N_2-s_2 N_1
 =\frac{2(N_2^2-N_1^2)}{d(s_1N_2+s_2N_1)}
 < \frac{N_2/N_1-N_1/N_2}{\sqrt{243d}}<1 .
\]
The left side is an integer. An odd kernel \(m\) accordingly supplies at most two targets per dyadic interval (from \(d=m,2m\)). Summing blocks and dyadic intervals proves \(O_\varepsilon(X^\varepsilon)\) misses through \(X\) for every \(\varepsilon>0\).

**Abundance refinement.** Outside a set of the same size, the number of strict good primes in the common window is \(P/2+O_\varepsilon(PY^{-b})\) with \(b=\min(\varepsilon/25,1/40)\). Set \(U_m=\sum_{p}(p/m)\) over the \(P\) candidate primes. Expanding \(U_m^6\) gives \(6!\sum_{n\in\mathcal S}(n/m)+O(P^5)\), since a repeated prime forces at most five freely chosen primes. When \(|U_m|>P Y^{-b}\), the leading expression is \(\gg P^6Y^{-6b}\) in absolute value because \(6b<1/3\). The same sieve counts \(O_\eta(Y^{4\eta+12b}(\log Y)^6)\) biased kernels. Take \(\eta=\varepsilon/10\) and use the determinant argument; removing the \(O(1)\) primes dividing \(F\) cannot affect the estimate. Thus selectors are usually redundant, not just existent.

**Smaller unconditional search ranges.** For any fixed \(\delta>0\), choose an integer \(r\ge6\) with \(2/r\le\delta\). Spread the interval down by choosing a different \(k\) in the same progression mod 4 to place its lower endpoint between \(Y^{2/r}\) and \(16Y^{2/r}\). Use \(r\) distinct primes instead of six: \(\binom Pr\gg Y^2/(\log Y)^r\) and the proof still gives \(O_\varepsilon(X^\varepsilon)\) misses with \(p=O(N^\delta)\). At \(p\asymp(\log N)^C\) for fixed \(C\ge2\), take \(r=\lfloor2\log Y/\log p_{\max}\rfloor\). The support is at most \(Y^2\), and \(\binom Pr\ge(P/r)^r=Y^{2-2/C+o(1)}\); only an \(O(r^2/P)=o(1)\) fraction of products can involve a prime dividing \(F\). This gives \(O_{C,\varepsilon}(X^{2/C+\varepsilon})\) misses, in particular \(O_\varepsilon(X^{1/4+\varepsilon})\) for the existing bit-length exponent 8 search. To apply the fixed-window computation to the bit-length rule, partition each short block additionally at changes of bit length or dyadic exponent; there are \(O(1)\) pieces and the common interval stays of uniform relative width. The same argument at \(p\asymp H^{\lfloor\log_2 H\rfloor+1}\), with \(H\) the bit length of \(N\), yields subpolynomial misses and a quasipolynomial search range in \(H\).

**Exact local count for a direct cubic-root implementation.** For \(p>5\), exactly \((p-(-3/p))/3\) targets modulo \(p\) have no simple root. In fact any nonempty fibre has a simple root. Count ordered pairs of distinct inputs with equal \(2u^3+u\): the conic \(2(u^2+uv+v^2)=-1\) has \(p-(-3/p)\) affine points, of which \(d_0=1+(-6/p)\) are diagonal. The two-root fibres are exactly the \(d_0\) distinct critical values (the two critical points, if present, are opposite and give opposite nonzero values). With \(n_j\) the number of \(j\)-point fibres, \(n_0=n_2+2n_3\) and \(2n_2+6n_3=p-(-3/p)-d_0\). This proves the formula. Checking the cubic directly can therefore accept about two thirds of the target residues at each prime, versus about half for the discriminant test. This is a local identity, not independence across moving windows. In implementation one can compute \(\gcd(2U^3+U-3N,U^p-U)\) using modular powering if the quicker discriminant test fails.

## Dirichlet GRH: a prime of order \((\log N)^2\) in the actual window

Write \(L=\log N\), \(H\) for the bit length and assume \(L\ge1000\). Choose the largest \(k\ge0\) in the prescribed progression mod 4 with \(x=(N/B)^{1/3}2^{-k}\ge2^{38}H^2\), and let \(y=(N/A)^{1/3}2^{-k}\). This \(k\) exists (already the first exponent works), and \(2^{38}H^2\le x<2^{42}H^2\) by maximality. Set \(h=x/155\), \(z=x+2h\); then \(z<y\) for both windows. Choose the first prime \(p\equiv1\bmod5\) with \((D/p)=-1\) in \((x,z)\); the resulting \(T=2^kp\) needs no rounding.

For existence let \(K_0=\mathbb Q(\zeta_5)\), \(K_1=K_0(\sqrt D)\), and \(G=2\psi^{(1)}_{K_0}-\psi^{(1)}_{K_1}\) in the notation of [Grenié–Molteni, Theorem 1.1](https://arxiv.org/abs/1312.4465). The two abelian fields have degrees 4 and 8: the sole quadratic subfield of \(K_0\) is real and \(D<0\). The absolute discriminants have logs below 5 and \(9L\), respectively, by the compositum discriminant inequality. On \([x,z]\), \(\log u<7\log L\) and \(\sqrt u\ge 2^{19} L\). Dropping the negative degree terms, the theorem bounds \(|G(u)-u^2/2|\) by
\[
u^{3/2}\{0.5375(9L+10)+16.1637\}
 +13u\log u+u\{1.0155(9L+10)+25.0257\}+9L+22
 <5Lu^{3/2}.
\]
The finite difference \(G(z)-2G(x+h)+G(x)\) gives the tent of height \(h\) with support \((x,z)\), whose main term is \(h^2\). The total analytic error is at most \(20Lz^{3/2}<21Lx^{3/2}\). For a good unramified rational prime, its degree-one coefficient is \(8\log p\) if \(p\equiv1\bmod5\) and \((D/p)=-1\), and zero otherwise. Absolute unwanted prime power and bad-prime costs are at most \(16h(\sqrt z\log z+\log(5F))<\frac12 Lx^{3/2}\). Finally \(h^2\ge(2^{19}/155^2)Lx^{3/2}>21.8Lx^{3/2}\). Hence some good prime contributes. No bound on least prime alone is used. Scanning the interval and checking Legendre symbols takes polynomial time in \(H\) under this hypothesis; this is a claim about scale selection, not the separate ternary-form representation algorithm. The inherited conditional seven-term cutoffs are unchanged: \(e^{531020}\) for all classes, \(e^{525920}\) on the hard classes.


Two practical consequences of the trade-off: for any desired fixed exception exponent \(\varepsilon\), take a fixed \(C>4/\varepsilon\) to retain a polynomial-size search in the bit length and an \(O_\varepsilon(X^\varepsilon)\) bound. And a potential failure of the fast construction must fail every usable prime in its interval, not just the first prime picked from an auxiliary sequence. Neither statement guarantees a solution for an individual exceptional target.


Two exact small-prime illustrations of the extra acceptance, both in the hard window at \(k=101\). For \(p=1021\), let \(T=2^{101}p\), \(N=90000T^3+22\). Then \(N\equiv T\equiv2\bmod5\); the only candidate prime \(1\bmod5\) in the window is 1021, \(D\equiv822\bmod1021\) is a nonzero square, and the three roots are \(137,170,714\) with derivatives \(305,852,882\) modulo 1021. For \(p=101\), use \(T=2^{101}p\), \(N=90000T^3+412\); the only candidate prime \(1\bmod5\) in the window is 101, and the two roots are 29 (derivative 98) and 36 (derivative 0). These examples certify scales only, at deliberately modest heights; they are not new norm-cutoff claims. The exact local fibre count was independently checked at all 666 primes \(7\le p\le5000\).


## Independent finite extension: a two-trillion four-term seed

The existing [C++ coverage verifier](../pollock_middle_axes_20261203/window_cover.cpp) was compiled with `g++ -std=c++20 -O3 -pthread` and run with fourth shift indices 0 through 256. All 13 adjacent windows were covered. For reproduction, run `./window octa LEFT RIGHT 256 WIDTH 8` with WIDTH equal to 2000000000 for the first window, 1500000000 from 1816000000000 to 1900000000000, and 2000000000 thereafter.

```text
octa [1800000000000, 1816000000000] shift indices 0..256 uncovered 0
octa [1816000000000, 1828000000000] shift indices 0..256 uncovered 0
octa [1828000000000, 1840000000000] shift indices 0..256 uncovered 0
octa [1840000000000, 1852000000000] shift indices 0..256 uncovered 0
octa [1852000000000, 1864000000000] shift indices 0..256 uncovered 0
octa [1864000000000, 1876000000000] shift indices 0..256 uncovered 0
octa [1876000000000, 1888000000000] shift indices 0..256 uncovered 0
octa [1888000000000, 1900000000000] shift indices 0..256 uncovered 0
octa [1900000000000, 1920000000000] shift indices 0..256 uncovered 0
octa [1920000000000, 1940000000000] shift indices 0..256 uncovered 0
octa [1940000000000, 1960000000000] shift indices 0..256 uncovered 0
octa [1960000000000, 1980000000000] shift indices 0..256 uncovered 0
octa [1980000000000, 2000000000000] shift indices 0..256 uncovered 0
```

With \(O(i)=i(2i^2+1)/3\), use the [previous exact lift](../pollock_two_bound_nets_20261204/README.md): if \(k\) terms cover \([C+1,L]\), one more term covers the upper endpoint \(L+O(i)\), with \(i\) largest satisfying \(2i(i-1)+1\le L-C\). The successive hole ceilings are 65,285,683, 11,579 and 309. With \(L=2,000,000,000,000\) initially, the lift gives:

| Terms | Last anchor | Inclusive endpoint |
|---:|---:|---:|
| 5 | 999,984 | 666,636,667,178,997,264 |
| 6 | 577,337,279 | 128,291,400,554,984,839,200,088,783 |
| 7 | 8,009,101,090,478 | 342,499,598,694,773,137,886,464,506,906,135,049,177 |

These are at-most-term bounds (allow zero padding). The seven-term prefix grew by about 42.7%. The known exact lower bound of seven terms, witnessed by 17, is unchanged. The unconditional all-target upper tail still starts at \(\exp(938570)\); the prime-selector results do not close the interval in between.

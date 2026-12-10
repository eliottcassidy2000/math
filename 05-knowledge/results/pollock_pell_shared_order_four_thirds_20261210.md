# Shared prime divisors of Pell orders beat the logarithmic Pollock edge scale

**Unconditional.** Fix an integral offset sum \(s\ge1\). For every \(\varepsilon>0\) there are infinitely many nonrigid positive integral triples of product \(m^3\), sum \(3m+s\), and norm excess
\[
 0<L-E(m,s)\ll_{s,\varepsilon}
       \frac{\sqrt m}{(\log m)^{4/3-\varepsilon}}.
\]
Moreover one can find such an \(m\) in \([X^{c_{s,\varepsilon}},X]\) for every sufficiently large \(X\), for some \(c_{s,\varepsilon}>0\). This improves the [moving Pell construction with a linear modulus](pollock_pell_linear_modulus_log_edge_20261210.md); it is an upper construction, not a lower bound for the next shell.

The improvement is to force many prime-power components of the Pell modulus to have local unit groups whose orders share the **same large prime**. The global unit costs a least common multiple, so this repeated prime must be paid for only once. No hypothesis about large multiplicative orders is needed.

## Prime packing in one progression

Choose fixed \(0<\gamma<1/2\) and \(0<\eta<1\). Put \(Y=(\log J)^B\), with \(B(1-\gamma)>1\). There is, for all large \(J\), a prime \(\ell\in[Y^\gamma,2Y^\gamma]\) such that
\[
 \#\{Y/2<p\le Y:p\equiv1\bmod24\ell\}
       \gg \frac{Y}{Y^\gamma\log Y}.
\]
For completeness, apply [Bombieri–Vinogradov](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/S0025579300005313) to the difference of the prime Chebyshev sums at \(Y\) and \(Y/2\), for these moduli \(24\ell\), all lying below the level \(Y^{1/2}/(\log Y)^C\) for any fixed \(C\). Summing the expected masses \(Y/(2\varphi(24\ell))\) over those prime \(\ell\) gives \(\gg Y/\log Y\) by the ordinary prime number theorem. The summed error is \(O(Y/\log^3Y)\); hence some progression has actual mass at least half its expected mass. Dividing by \(\log Y\) gives the displayed count. If stated for the von Mangoldt sums, the total contribution of higher prime powers here is \(O(Y^{1/2+\gamma}\log^2Y)=o(Y/\log Y)\).

Take \(n=\lfloor\eta\log J/\log Y\rfloor\) distinct such \(p\); the inequality \(B(1-\gamma)>1\) ensures more are available than needed. Each \(p\equiv1\bmod24\) has both \(2\) and \(-6\) square mod \(p\), by quadratic reciprocity. In particular \(3j^2+2=0\bmod p\) has roots, so choose one per \(p\). Their product is at most \(Y^n\le J^\eta\). The Chinese remainder theorem therefore gives \(j\in[J,2J)\) satisfying all the root conditions at once.

## Least common multiple, not product

Set \(w=4s(3j^2+2)\), and let \(K_j\) be the order of the Pell unit \(3+2\sqrt2\) mod \(4w\), in the norm-one group. For an odd prime power \(q^e\parallel 4w\), the local group order is \(q^{e-1}(q-(2/q))\), as in the [linear modulus construction](pollock_pell_linear_modulus_log_edge_20261210.md#2-bounded-order-loss-on-a-positive-density-set-of-slopes). The 2-primary part of the modulus is bounded in terms of \(s\). The local group order at each of our \(n\) selected \(p\)'s is divisible by \(\ell\), because \((2/p)=1\) and \(p\equiv1\bmod\ell\). For arbitrary positive integers, if \(n\) among them are divisible by the same prime \(\ell\), then their least common multiple is at most their product divided by \(\ell^{n-1}\): the sum of their \(\ell\)-valuations exceeds the maximum by at least \(n-1\). This remains true in the presence of unselected local factors. Hence
\[
 K_j\ll_s
   \frac{w}{\ell^{n-1}}\prod_{q\mid 3j^2+2}(1+q^{-1})
   \ \le\ J^{\,2-\eta\gamma+o(1)} .
\]
To see that the Euler product contributes \(J^{o(1)}\), split at \(\log J\), use the elementary harmonic bound for the reciprocal sum of the smaller \(q\), and use \(O(\log J)\) distinct factors for the larger ones. Also \((n-1)\log \ell\ge\eta\gamma\log J-O(\log Y)\). This argument does not multiply presumed savings in the actual local unit orders: it uses the exact shared divisor of the known *group* orders and takes their least common multiple.

## Height calibration

As \(\eta\uparrow1\) and \(\gamma\uparrow1/2\), we can, for any fixed \(a>3/2\), choose these parameters so that \(K_j\le J^a\) at one such \(j\in[J,2J)\) for every large \(J\). Take \(k\) to be the first positive multiple of \(K_j\) at least \(J^a\); then \(J^a\le k\le2J^a\). Apply the previous Pell construction with the norm-one unit raised to \(k\). Its calibration only requires \(P\equiv1,\ Q\equiv0\bmod4w\), which holds by definition. The seed is changed by an exponential factor in \(k\); all slope and seed parameters have polynomial size in \(J\). Thus \(\log m\asymp_{s,a}J^a\). The previous exact shell conversion gives \(L-E\asymp_s\sqrt m/j^2>0\), once the Pell-amplified parameter is large. Consequently this family has excess \(\ll_{s,a}\sqrt m/(\log m)^{2/a}\). Taking \(a\) near \(3/2\) proves the result. Choosing \(J\) a sufficiently small fixed multiple of \((\log X)^{1/a}\) also gives \(X^{c_{s,a}}\le m\le X\).

The [finite replay](../../04-computation/verify_pollock_pell_shared_order_four_thirds_20261210.js) verifies the prime-packing CRT and exact lcm saving for five common primes, and checks the inherited norm-lift congruence at four small full moduli. It does not test the asymptotic theorem.

This isolates an analytic input: a larger uniform level for finding many primes \(1\bmod24\ell\) with \(\ell\) itself prime would improve the exponent via the same CRT budget. The proof uses only the classical one-half level. Archive draws: [the marked lattice obstruction](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed) motivates retaining the modular return condition; [Pisano clocks](https://github.com/eliottcassidy2000/math/commit/71d54bd8fc1150df722babf9250f7c039d99db98) motivate combining periods by lcm; the [overlap audit](https://github.com/eliottcassidy2000/math/commit/5080649079daace63bc4bee8943b778349a7eea0) motivates charging the shared divisor only once.

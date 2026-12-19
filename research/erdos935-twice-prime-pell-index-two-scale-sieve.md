# Two roughness scales give a sieve bound for the twice-prime Pell rail

On the [remaining twice-prime rail](./littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md), the center is \(q_{4j}\), where \(n=4P_{2j}^2\). Let S(Y) count indices \(j≤Y\) with \(q_{4j}\) having prime squarefree kernel. Then
\[
 S(Y)\ll \frac{Y}{(\log Y)^{7/8}(\log\log Y)^{1/8}}.
\]
Consequently the residual starts \(n≤X\) number at most
\[
 O\!\left(\frac{\log X}{(\log\log X)^{7/8}(\log\log\log X)^{1/8}}\right).
\]
This is a count for the one remaining twice-prime family, **not** the count for all fixed-fraction outliers in #935(iii), and not a finiteness theorem.

## Keep the two divisor exclusions on the same index

Work on \(J≤j<2J\). The [uniform linear multiplier fence](./erdos935-companion-pell-uniform-linear-multiplier-fence.md) excludes all odd primes not congruent to 1 modulo 16 up to \(z=J^{1/16}\), since its sufficient inequality \(j≥\ell(3\ell-1)/2\) holds throughout this range for large J. This is the first scale, of prime density 7/8. The [effective height budget](./erdos935-twice-prime-pell-rail-uniform-roughness-and-factor-budget.md) independently excludes every odd prime up to \(w=c(\log J)^{1/5}\) with fixed sufficiently small c. In the second scale it is the **remaining** class 1 modulo 16 that matters. Thus any survivor avoids
\[
 \mathcal P=\{\ell≤z:\ell\text{ odd prime},\ \ell\not\equiv1\pmod{16}\}
 \ \cup\
 \{\ell≤w:\ell\text{ prime},\ \ell\equiv1\pmod{16}\}.
\]
The power of 2 is deliberately left unrestricted.

## Upper-bound sieve with the actual errors

Put \(R=\lfloor J^{1/4}\rfloor\) and let \(\mathcal D\) be squarefree numbers at most R supported on \(\mathcal P\). Write \(G=\sum_{d\in\mathcal D}1/\varphi(d)\). Selberg weights give
\[
 S([J,2J)) \le J/G+O(R^2).
\]
For completeness, take \(y_b=\mu(b)/(G\varphi(b))\) on \(\mathcal D\), and solve \(y_b=\sum_{b\mid d}\lambda_d/d\) by Möbius inversion. Then \(\lambda_1=1\), and
\[
 \sum_{d,e}\frac{\lambda_d\lambda_e}{[d,e]}=\sum_b\varphi(b)y_b^2=1/G
\]
by the divisor identity for the gcd. Counting integers after squaring \(\sum_{d\mid j}\lambda_d\) is an upper bound for all survivors. In the inverted formula
\[
 |\lambda_d|=\frac{d}{G\varphi(d)}
 \sum_{\substack{s≤R/d,\ (s,d)=1\\s\ \mathrm{squarefree,\ supported\ on}\ \mathcal P}}\frac1{\varphi(s)}
 \le1 .
\]
For the inequality multiply the s-sum by \(\sum_{e\mid d}1/\varphi(e)=d/\varphi(d)\); every es appears in G. The CRT rounding error is therefore \(O(R^2)\).

Normalize the full weight \(\mu^2(d)/\varphi(d)\) on divisors of \(\prod_{\ell\in\mathcal P}\ell\). This selects each prime independently with probability \(1/\ell\); the expected \(\log d\) is at most \(\sum_{\ell≤z}\log\ell/\ell=(1+o(1))\log z\). Markov's inequality shows that a fixed positive fraction of the weight lies below R. Hence \(1/G\ll\prod_{\ell\in\mathcal P}(1-1/\ell)\).

Mertens in the reduced residue classes modulo 16 now gives
\[
 \prod_{\ell\in\mathcal P}(1-1/\ell)
  \asymp (\log z)^{-7/8}(\log w)^{-1/8}
  \asymp (\log J)^{-7/8}(\log\log J)^{-1/8}.
\]
The rounding error is smaller. Summing the dyadic index intervals proves the result, and \(\log n\asymp j\) gives the start variable.

The useful distinction from the older [moving cofactor sieve](./hardy-erdos935-growing-cofactor-pair-sieve.md) is the carrier: this sieve runs on the **Pell index**, not the original integer or its cubic-core pair. The two prime families cannot be priced using just a single cutoff. Nothing here assumes that the surviving residue classes actually give prime squareclass.

## Sharper count: almost every possible survivor has odd part 1 or prime

Use the [least-odd-divisor refinement](./erdos935-pell-uniform-square-gap-with-dyadic-base-exceptions.md). For all sufficiently large J, a surviving j in [J,2J] with least odd prime \(\ell≤\sqrt J\) must have \(\ell\mid q_{2^{a+2}}\), where \(a=v_2(j)\). The size hypothesis of that refinement holds throughout \(\ell≤\sqrt J\). Such an \(\ell\) is at least \(2^{a+4}+1\) by the dyadic base's order condition, and it exceeds \(w=c(\log J)^{1/5}\) by the effective height budget. Moreover \(\log q_{2^{a+2}}=O(2^a)\).

For any \(W≥2\), the total reciprocal density of exceptional progression moduli with \(\ell>W\) is bounded by
\[
 \sum_{a≥0}2^{-a}\!
   \sum_{\substack{\ell\mid q_{2^{a+2}}\\\ell>W}}\ell^{-1}
 \ll \sum_{a≥0}\frac1{\max(W,2^a)\log(2\max(W,2^a))}\ll 1/W.
\]
The middle bound uses the log of the dyadic base to bound its number of prime divisors above \(\max(W,2^a)\). This is a marked progression count, not an independence assumption.

Discard \(a>\frac14\log_2 J\) at cost \(O(J^{3/4})\). The remaining number of pairs \((a,\ell)\) is \(O(J^{1/4})\) by the same log-of-base count. For \(\ell>z=J^{1/16}\), the trivial interval count in those progressions is consequently \(O(J/z+J^{1/4})\). For \(w<\ell≤z\), write \(j=2^a\ell b\) and use the two-scale sieve above on b with the **same** excluded family. Removing 2 and \(\ell\equiv1\pmod{16}\) with \(\ell>w\) removes no prime from its forbidden set. The interval length is \(H\gg J^{11/16}\), so \(R=H^{1/4}\) still makes the Markov argument valid for the fixed \(z=J^{1/16}\). Summing the individual \(O(H^{1/2})\) errors costs \(O(J^{3/4})\). The main terms sum to
\[
 O\!\left(\frac{J}{w(\log J)^{7/8}(\log\log J)^{1/8}}\right)
 =O\!\left(\frac{J}{(\log J)^{43/40}(\log\log J)^{1/8}}\right).
\]

It remains to consider least odd divisor \(>\sqrt J\). If the odd part is composite, it is a product of exactly two primes between \(\sqrt J\) and \(2\sqrt J\), and \(a=0\); three factors would exceed \(2J\). There are \(O(J/(\log J)^2)\) such products. Therefore the total number of survivors **not** of the form \(2^a\) or \(2^a\ell\) for a prime \(\ell\) satisfies the displayed \(43/40\) bound. Finally \(\sum_a\pi(2J/2^a)=O(J/\log J)\) (split the sum at \(2^a=\sqrt J\)), giving the stronger **\(S(Y)\ll Y/\log Y\)** overall. In original starts this is \(O(\log X/\log\log X)\). There is still no exclusion of the prime odd-part family itself.

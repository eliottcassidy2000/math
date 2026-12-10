# Dirichlet GRH gives near-full Collatz parity words on divisor-balanced starts

**CONDITIONAL** total-variation theorem; **UNCONDITIONAL** coarse descent corollary. No statement about convergence of individual trajectories or a proof of GRH is claimed. This joins the [archived divisor-balance shape](collatz_mod6_20260917_divisor_balance_family.md), its [marked-prime counting expansion](divisor_balance_marked_prime_secondary_expansion_20261210.md), and the distinction in the [Collatz digit-chain session](procgen_repunit_20260924_digits_rotation_repunits.md) between a Haar word law and the distribution on an arithmetically selected set of integers.

Let \(\mathcal S_X\) be the odd integers in \([X,2X]\) of the form \(p^2qr\) with distinct primes and \(q<r\). Define the shortcut map
\[
 T(n)=\begin{cases}n/2,&n\text{ even},\\(3n+1)/2,&n\text{ odd}.\end{cases}
\]
Choose \(n\) uniformly from \(\mathcal S_X\). Assume GRH for Dirichlet characters of power-of-two conductor. For every fixed \(0<\varepsilon<1\) and every integer \(1\le k\le(1-\varepsilon)\log_2 X\), the law of the first \(k\) parity bits of \(n,T(n),\dots\) differs in total variation by
\[
 O_\varepsilon\big((\log\log X)^{-1}\big)
\]
from the law with the first bit odd and the remaining \(k-1\) bits independent and fair. The assertion is uniform over events in the growing parity word, not an asymptotic for each individual rare word relative to its own mass.

## 1. Most starts are controlled by one long prime variable

The archive count (including the correction for roles involving \(2\)) gives
\[
 |\mathcal S_X|\sim (P(2)-1/4)\,\frac{X\log\log X}{\log X}.
\]
For clarity, first restrict the repeated prime to \(p>2\) in the marked expansion; excluding a simple prime equal to \(2\) costs \(O(X/\log X)\). For that last bound sum \(\pi(X/p^2)\) over \(p\le(\log X)^3\), using the prime upper bound, and use \(O(X/(\log X)^3)\) for the rest.

Set \(\delta=\varepsilon/2\), and retain \(p\le(\log X)^3\) and \(q\le X^\delta\), where \(q\) is the smaller simple prime. Discarding larger \(p\) costs at most \(O(X/(\log X)^3)\) by the trivial \(X/p^2\) bound per \(p\). For the surviving \(p\) with \(q>X^\delta\), the variable \(q\) is at most \(\sqrt{2X}/p\) and \(\log(2X/(p^2q))\gg\log X\). Therefore at most
\[
 O\!\left(\frac{X}{\log X}
     \sum_p p^{-2}\sum_{X^\delta<q\le\sqrt{2X}}\frac1q\right)
       =O_\varepsilon(X/\log X)
\]
such tuples occur, by the prime reciprocal estimate. Thus the discarded proportion is \(O_\varepsilon(1/\log\log X)\). On the retained bank \(r\) runs in \([X/(p^2q),2X/(p^2q)]\); since \(\delta<1/2\), the lower bound eventually exceeds both \(q\) and \(p\). Only \(p\ne q\) and oddness need to be separately imposed. Unique factorization means that these tuples count distinct starts exactly once.

## 2. Fourier on the dyadic units before reading the parity path

Put \(M=2^k\). For every nonprincipal \(\chi\bmod M\), the standard sharp GRH character bound from the Dirichlet explicit formula gives
\[
 \left|\sum_{r\le y,\ r\text{ prime}}\chi(r)\right|
      \ll \sqrt y\,\log^2(2My).
\]
Here the zero-count input is the [Dirichlet conductor-height count](https://arxiv.org/abs/2005.02989); the explicit formula summed to height comparable to \(y\) gives the logarithmic-square bound for the von Mangoldt-weighted sum, after which prime-power removal and partial summation suffice. An imprimitive character modulo \(2^k\) has the same bound via its inducing character; the only missing Euler prime is 2. There is no need to assume GRH for odd conductors.

For the retained family, sum first over \(r\), multiplying by the unit-modulus \(\chi(p)^2\chi(q)\) and taking absolute values over the smaller two variables. The unnormalized nonprincipal Fourier coefficient is
\[
 \ll X^{1/2}(\log X)^2
      \sum_{p\le(\log X)^3}\frac1p
      \sum_{q\le X^\delta}\frac1{\sqrt q}
 \ll X^{(1+\delta)/2}(\log X)^3 .
\]
Normalize by the retained cardinality, comparable to \(X\log\log X/\log X\). Parseval on \((\mathbb Z/M\mathbb Z)^\times\), followed by Cauchy–Schwarz, bounds the total variation distance to its uniform law by half the square root of the sum of the squared nonprincipal coefficients. Using \(\varphi(M)\le X^{1-\varepsilon}\), this is
\[
 \ll_\varepsilon X^{-(\varepsilon-\delta)/2}(\log X)^4
     = O_\varepsilon(X^{-\varepsilon/4}(\log X)^4).
\]
Adding the discarded fraction proves the residue result. Controlling the average Fourier norm, rather than substituting the pointwise character bound into each progression separately, is what allows almost the full dyadic address.

Finally the first \(k\) shortcut parity bits are an exact bijection from residues modulo \(2^k\) to binary words of length \(k\). Inductively two lifts of a fixed residue modulo \(2^{k-1}\) agree in the first \(k-1\) bits, and their states at time \(k-1\) differ by the odd integer \(3^u\) modulo 2, where \(u\) is the common earlier odd-step count. Hence their next bits differ. Restricting the bijection to odd residues fixes the first bit and transports the total-variation estimate unchanged.

## 3. A coarse conclusion needs no GRH; full-word entropy has a ceiling

For every fixed \(\eta>0\), almost all of these starts satisfy
\[
 T^{\lfloor\log_2 X\rfloor}(n)\le X^{\log_2\sqrt3+\eta}.
\]
In fact this weaker statement follows unconditionally. A binomial deviation above \(k(1/2+\nu)\) in the \(k\)-bit parity cube has exponentially small uniform mass for each fixed \(\nu>0\). For \(k=\lfloor\log_2 X\rfloor\), each starting residue modulo \(2^k\) occurs at most three times in \([X,2X]\); the total number of bad integers is therefore \(O_\nu(X^{1-c_\nu})\), negligible even against the sparse \(|\mathcal S_X|\). On the complement, composing the affine steps gives
\[
 T^k(n)=3^{u}2^{-k}n+E_k,\qquad 0\le E_k\le (3/2)^k-1.
\]
The error bound follows by the recurrence \(E_{j+1}\le(3/2)E_j+1/2\). Choosing \(\nu\) small enough gives the exponent shown. Thus GRH is used for the stronger uniform distribution of the entire word, not for this coarse drift statistic.

Conversely if \(2^{k-1}\) is much larger than \(|\mathcal S_X|\), the word law is supported on at most \(|\mathcal S_X|\) words and its total variation distance from uniform tends to \(1\). The near-full theorem does not claim a word law beyond the sample entropy ceiling, nor independence of successive blocks on the same deterministic trajectory.

## 4. Short intervals and independence from the two small-factor marks

The method also gives a marked, short-interval version. Fix \(0<\rho<1/2\) and \(\varepsilon>0\). Replace \([X,2X]\) by any \([X,X+H]\) with \(X^{1/2+\rho}\le H\le X\), and allow \(2^k\le (H^2/X)X^{-\varepsilon}\). Under the same GRH, including RH for conductor 1, the **joint** law of the marked pair \((p,q)\) and the first \(k\) bits differs by \(O_{\rho,\varepsilon}(1/\log\log X)\) in total variation from the actual marginal law of \((p,q)\) times the uniform odd-first-word law. The original dyadic theorem is a special case that did not need to posit RH for the principal term separately.

To prove this, take \(\delta=\min(\rho,\varepsilon/2,1/4)\) in the retained bank. For each retained \(p,q\), the long factor \(r\) has interval length \(H/(p^2q)\) and typical size \(X/(p^2q)\). Its prime count is comparable to \(H/(p^2q\log X)\) uniformly: the logarithmic-integral main term has that size, and the conductor-1 square-root error divided by this is
\[
 O\!\left(\frac{\sqrt X}{H}\,p\sqrt q\,(\log X)^3\right)=o(1).
\]
This also proves that the retained starts number \(\asymp H\log\log X/\log X\), using the reciprocal-prime sum (for the lower bound even the fixed repeated prime \(p=3\) suffices). For a nonprincipal character the same square-root bound, followed by Parseval at **this fixed pair**, gives conditional total variation
\[
 \ll \sqrt{2^k}\frac{\sqrt X}{H}\,p\sqrt q\,(\log X)^3
       \ll X^{-\varepsilon/4}(\log X)^6 .
\]
Multiplication by the fixed odd number \(p^2q\) just permutes the units modulo \(2^k\). This bound is uniform in the retained marks, so averaging over their actual law does not change it.

For completeness the rejected fraction remains small on such intervals. For \(p>(\log X)^3\), each possible smaller prime \(q\le\sqrt{2X}/p\) contributes at most \(H/(p^2q)+1\) choices even before asking for primality. The resulting total is
\[
 \ll H\log\log X/(\log X)^3+\sqrt X\log\log X .
\]
For \(p\le(\log X)^3\) but \(q>X^\delta\), the available interval for \(r\) has length at least \(H/(p\sqrt{2X})\gg X^\rho/(\log X)^3\), so [the Brun–Titchmarsh interval bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) gives \(O_\rho(H/(p^2q\log X))\) choices. The bounded tail of the reciprocal-prime sum then gives \(O_{\rho,\delta}(H/\log X)\) rejected tuples. Both losses are negligible at the displayed relative rate. Replacing the retained marginal by the full marginal costs at most one additional discarded-fraction error. This permits arbitrary joint events involving the parity word and the two marked smaller roles, without asserting independence of successive time blocks.

**Next test:** approach the entropy ceiling with a logarithmic rather than power gap in the modulus, or obtain an unconditional full-word range using the power-of-two conductor structure.

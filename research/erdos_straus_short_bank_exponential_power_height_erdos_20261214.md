# A stretched-exponential prime height barrier for nearly full Type II banks

Fix \(m\ge4\). Write \(\Delta_p(K)=K+\lfloor K/m\rfloor-S_p(K)\) for the deficit in the [sharp short Type II count](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md), for \(1\le K<p\). Set
\[
                       \beta_* = 1-\tfrac12e^{-1/4}=0.6105996\ldots.
\]
For each fixed \(1/2<\beta<\beta_*\), there are positive constants \(c_{m,\beta},d_{m,\beta}\) such that for all sufficiently large \(K\),
\[
  \Delta_p(K)<c_{m,\beta}K/\log K
   \quad\Longrightarrow\quad
  \log p\ge d_{m,\beta}K^\beta .
\]
In particular exact saturation requires \(p\ge\exp(\Omega_m(K^{0.61}))\). This improves the [smooth-number barrier](https://github.com/eliottcassidy2000/math/blob/2dda9f63049840fc1ea4c73cf63fe77eb4edf7a4/research/erdos_straus_extremal_short_bank_requires_large_prime_20261214.md). It concerns saturation, not the presence of a first witness.

## 1. Marked prime-index rows

Let \(X=K/m\), and use primes \(\ell\in(X/2,X]\) as row labels \(Y=m\ell\). Put \(D_\ell=m^2\ell-1\). Use the inherited two-residue fact: a double here forces \(D_\ell\mid p+m\) or \(D_\ell\mid mp+1\). Indeed no higher Pell level can have prime \(Y/m\), and the only ordinary gcd scales are 1 and \(\ell\). Thus every prime factor coming from a doubled marked row divides the same integer \((p+m)(mp+1)\).

## 2. Most of the logarithmic mass cannot stay below \(X^\beta\)

The total \(\sum_\ell\log D_\ell\) is \((1+o(1))X/2\) by the prime number theorem. Choose \(a<1/2\) close enough to \(1/2\) that
\[
               a+2\log\bigl((1-a)/(1-\beta)\bigr)<1.
\]
Such a choice exists exactly for the stated range of \(\beta\), by continuity at \(a=1/2\). For prime factors use the following three estimates, all with the condition \(q^k\mid D_\ell\) equivalent to one reduced class of \(\ell\) modulo \(q^k\); primes dividing \(m\) cannot occur.

* **Small primes \(q\le X^a\):** [Bombieri–Vinogradov](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-large-sieve/4AE92826645F6F3393D30AF0D2767346), in its prime-counting form at both endpoints, gives
\[
 \sum_{q\le X^a}\log q \,\#\{\ell:q\mid D_\ell\}
   = (a+o(1))X/2 .
\]
The main term uses \(\sum_{q\le Z}(\log q)/(q-1)\sim\log Z\). The log weight costs at most \(\log X\) in the summed error, harmless by choosing the usual power saving in that theorem.
* **Middle primes \(X^a<q\le X^\beta\):** [Brun–Titchmarsh](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED) on the interval of length \(X/2\) gives at most \(X/((q-1)\log(X/(2q)))\) primes in the class. Summing the log weights and using the prime number theorem by partial summation bounds their contribution by
\[
 (1+o(1))X\int_a^\beta \frac{dt}{1-t}
   =(1+o(1))X\log((1-a)/(1-\beta)).
\]
The denominator is uniformly a positive constant times \(\log X\) throughout this fixed range.
* **Repeated prime powers \(q^j\), \(j\ge2\):** for moduli up to \(X^{1/4}\), the same averaged theorem applies and the main term is \(O(X/\log X)\) by convergence of \(\sum_q\sum_{j\ge2}\log q/\varphi(q^j)\). For larger powers count all \(\ell\) by \(X/q^j+1\). The first parts sum to \(o(X)\) by convergence, and the \(+1\) parts contribute \(O_m(\sqrt X\log^2 X)\) because \(q^j\le m^2X\). Thus all repeated-power log mass is \(o(X)\).

A positive fraction of the total log mass must therefore come from primes \(q>X^\beta\). Each marked row contributes \(O_m(\log X)\), so at least \(\gg_{m,\beta}X/\log X\) marked rows have such a prime factor. This uses distribution below and above square-root scale only through classical unconditional theorems; it does not assume a largest-prime-factor conjecture.

## 3. Turn the mass into a height

If the deficit is less than a sufficiently small multiple of \(K/\log K\), at least half of the marked rows found above must double. Choose one large factor \(q\) from each. Since an individual \(q\) is possible only in one class of \(\ell\bmod q\), it is chosen by at most \(X/q+1=O(X^{1-\beta})\) rows. Thus the product \((p+m)(mp+1)\) contains \(\gg X^\beta/\log X\) distinct primes \(q>X^\beta\). Each contributes at least \(\beta\log X\) to its logarithm, proving the claimed height bound. Equivalently, below \(\exp(d_{m,\beta}K^\beta)\), a constant multiple of \(K/\log K\) short witnesses must be missing.

The two-residue mechanism is essential: it turns a log-mass statement on prime-input linear forms into a constraint on two fixed integers of the output prime, not on an average of independent local products.

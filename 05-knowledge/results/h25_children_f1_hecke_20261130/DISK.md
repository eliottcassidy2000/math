# A disk lower bound from prime and sevenfold tournaments above the verified prefix

**PROVED, using the FINITE-EXACT prefix.** The rooted spacer construction supplies primes well above the repository's verified consecutive range. In the table \(n,n'\) are the orders of the two explicit tournaments. Trial division through the integer square root verifies primality. The path counts follow at every width from the rooted-coefficient formula, so they do not require enumerating paths on 47 vertices. [Rooted boards and formula](CHILDREN.md) · [Integer checks](ports.py)

| \(a\) | \(k\) | \(p=a+34\cdot2^k\) | \(7p\) | \(n,n'\) |
|---:|---:|---:|---:|---:|
| 27 | 30 | 36,507,222,043 | 255,550,554,301 | 37, 38 |
| 25 | 40 | 37,383,395,344,409 | 261,683,767,410,863 | 47, 47 |

Let \(B=4{,}294{,}969{,}295\) be the inherited certified prefix endpoint, \(Q\) be these two primes, \(P\) the odd primes at most \(B\) other than 7, and \(U\) the primes \(B/7<p\le B\). Write \(E(V)=\prod_{p\in V}(1-p^{-2})^{-1}\). If \(N_{\mathcal H}(R)\) counts nonzero disk points whose coordinate gcd is an attained height, then
\[
\lim_{R\to\infty}\frac{N_{\mathcal H}(R)}{\pi R^2}
\ \ge\
\frac{1}{\zeta(2)}
\left[\frac{E(P)E(Q)}{1-7^{-2}}-\frac{1+3^{-2}}{49}E(U)\right].
\]

Indeed all \(p\in P\) have witnesses, as do \(7p\) when \(p\in P\setminus(U\cup\{3\})\), and \(49,63,343\). The two primes in \(Q\) each supply both witnesses. Take arbitrary ordinal sums, which multiply path counts. For \(h=7^a m\) with prime support of \(m\) in \(P\cup Q\), if \(a=0\) or \(a\ge2\) the witnesses realize \(h\), since the exponents 2 and 3 generate all \(a\ge2\). For \(a=1\), a factor \(p\mid m\) with a certified \(7p\), or \(9\mid m\), suffices. The remaining \(m\)'s are \(3^e u\), \(e=0,1\), with all primes of \(u\) in \(U\). This gives exactly the subtracted term for the semigroup under consideration. Each height \(h\) contributes \(1/(\zeta(2)h^2)\) to the limiting disk fraction. [THM-4875(D), prefix through \(2^{32}\)](../../../01-canon/theorems/THM-4875-old-mark-digit-lower-bound-lorentzian-gadget-adjoint-and-one-apex-joins-realise-every-odd-number-to-2-32-except-7-and-21.md) · [All-order disk formula](../prime_cycles_gauss_chanpak_20261129/CIRCLE.md)

The closure of the finite prefix by ordinal sums alone has exactly the same expression with \(E(Q)=1\). To see equality for that closure, factor any prefix height. If its 7-adic valuation is one it fits one of the certified cases for \(m\), as \(m\le B/7\) and the heights 7 and 21 are absent. Conversely every generator listed for that smaller semigroup belongs to the prefix. The improvement from the two prime pairs is therefore strictly positive even after saturating the whole prefix by multiplication.

This gain also applies on top of the larger finite bank incorporating the earlier Zeckendorf ribbon, frontier generators and target-specific certificates. In the notation of its exact \(L_{\rm targets}\) formula, multiply the first (positive) term inside the braces by \(E(Q)\) and leave the subtracted term as given there. Both primes in \(Q\) exceed \(B\), are distinct from all earlier external prime generators, and exceed every composite generator in \(J\). Valuation at either one therefore gives an independent new exponent. Each also supplies the missing factor 7 at 7-adic valuation one. The earlier numerical bound on the deficit, \(9.314\cdot10^{-12}\), already uses the prime tail; the expression here increases its underlying constructive lower bound. [Earlier prefix extension and exact target density](../gauss_zeckendorf_sevenfold_20261129/TARGETS.md) · [Numerical prime-tail certificate](../gauss_zeckendorf_sevenfold_20261129/DENSITY.md)

There is also a way to certify further contributions beyond *any* fixed finite prime support. Given a finite set \(S\) of odd primes, choose \(k\) a positive multiple of the multiplicative orders of 2 modulo \(p^{1+v_p(59)}\) for every \(p\in S\). For \(h=25+34\cdot2^k\), this forces \(v_p(h)=v_p(59)\) for all \(p\in S\), since \(h\equiv59\) to each stated modulus. Choose \(k\ge3\) with \(h>59\). Then \(h\) has a prime factor outside \(S\). Both \(h\) and \(7h\) are attained. Iterating after adjoining their prime factors constructs an infinite sequence of attained pairs outside the successive multiplicative closures. This proof yields composite witnesses as well. It does not extract a tournament of height equal to an arbitrary individual prime divisor.

The full disk constant from the conjectured spectrum is \(3/4-10/(441\zeta(2))\). An additional omitted height \(m\) costs exactly \(1/(\zeta(2)m^2)\). The positive improvements above do not bound that deficit by arbitrarily small numbers for all possible omitted \(m\). **OPEN:** coverage of every remaining prime and sevenfold prime, equivalently the missing lower bound.

# Divisor switching gives every logarithmic exponent below two at the Pollock edge

Fix an integral offset sum \(s\ge1\). For every \(\gamma<2\) there are infinitely many nonrigid positive integral triples of product \(m^3\), sum \(3m+s\), and norm excess over the sharp edge
\[
 0<L-E(m,s)\ll_{s,\gamma}\frac{\sqrt m}{(\log m)^\gamma}.
\]
For each sufficiently large \(X\), such an \(m\) can be chosen in \([X^{c_{s,\gamma}},X]\) for a fixed \(c_{s,\gamma}>0\). For \(s=1\) these triples are primitive. This is an upper construction, not a matching lower bound on the next shell.

The [previous shared-period construction](https://github.com/eliottcassidy2000/math/commit/13056101) obtained every exponent below \(4/3\) by requiring the common divisor of the local group orders to be a prime. It need not be prime. Switching to the small complementary divisor of \(p-1\) lets the shared modulus be almost as large as the primes, with classical distribution estimates only.

## Find a large common modulus via its complementary divisor

Fix \(\tfrac12<\theta<1\). For a large \(Y\), put \(Q=Y^\theta\) and \(Z=Y/Q\). Count pairs consisting of an integer \(d\in[Z,2Z]\) and a prime \(p=1+dq\) with \(q\in[Q,2Q]\) divisible by 24. For fixed \(d\) this is the progression \(1\bmod24d\) over an interval of length \(dQ\), with endpoints \(dQ+1\) and \(2dQ+1\). These endpoints are at most \(4Y+1\), and the moduli \(24d\) are \(O(Y^{1-\theta})\), strictly below the square-root barrier.

The maximal-in-endpoint [Bombieri–Vinogradov estimate](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/S0025579300005313) gives summed absolute error \(O_A(Y/(\log Y)^A)\) for the difference of the von Mangoldt sums at these endpoints. If necessary remove prime powers crudely with total error \(O(Z\sqrt Y\log^2Y)=o(Y/(\log Y)^A)\) for every fixed \(A\); endpoint rounding is negligible as well. The summed main term is
\[
 \sum_{Z\le d\le2Z}\frac{dQ}{\varphi(24d)}\gg ZQ=Y .
\]
Thus there are \(\gg_\theta Y/\log Y\) pairs (divide weighted counts by the largest \(\log p\)). Since only \(O(Q)\) values of \(q\) occur, some \(q\asymp Y^\theta\), divisible by 24, has \(\gg_\theta Y^{1-\theta}/\log Y\) distinct primes \(p\le4Y+1\) in the class \(1\bmod q\). Distinct \(d\)'s for this \(q\) give distinct primes. No distribution to the large moduli \(q\) was assumed.

## Pack the Pell modulus for every large slope interval

Given a large slope scale \(J\), take \(Y=(\log J)^B\) with \(B(1-\theta)>1\). Fix \(0<\eta<1\), and select
\[
 n=\left\lfloor\frac{\eta\log J}{\log(5Y)}\right\rfloor
\]
of the primes just constructed; there are more than needed. They all have \(p\equiv1\bmod24\), so \(2\) and \(-6\) are squares modulo \(p\). Each therefore admits a root of \(3j^2+2\equiv0\bmod p\). Their product is at most \(J^\eta\), so the CRT gives such a \(j\in[J,2J)\).

Let \(w=4s(3j^2+2)\), and \(K_j\) be the order of the Pell unit \(3+2\sqrt2\) modulo \(4w\). For each selected prime \(p\), the local group order is \(p^{e-1}(p-1)\) with \(e=v_p(4w)\), and is divisible by \(q\). The local orders at other odd primes are \(p^{e-1}(p\pm1)\), while the dyadic cost is bounded in terms of \(s\). The global order divides the least common multiple. For each prime dividing the composite shared divisor \(q\), the sum of valuations across the local group orders exceeds their maximum by at least \((n-1)v_\ell(q)\), regardless of which order has the maximum. Hence
\[
 K_j\ll_s \frac{j^2}{q^{n-1}}\prod_{p\mid 3j^2+2}(1+p^{-1})
 \le J^{\,2-\eta\theta+o(1)} .
\]
Here \((n-1)\log q=(\eta\theta+o(1))\log J\), and the Euler product is at most \(1+\log(3j^2+2)\) by expanding into squarefree divisors.

Given \(\gamma<2\), choose \(a>1\) with \(2/a>\gamma\), then pick \(\eta,\theta<1\) sufficiently close to 1 that \(2-\eta\theta<a\). Use the first multiple \(k\) of \(K_j\) at least \(J^a\), so \(J^a\le k\le2J^a\). The [calibrated moving Pell construction](https://github.com/eliottcassidy2000/math/commit/26a77b5185ded65fbca0d70b5d8c70d81119846a) gives \(\log m\asymp_{s,a}J^a\) and \(0<L-E(m,s)\asymp_s\sqrt m/j^2\). This proves the gain and, by setting \(J\) a sufficiently small fixed multiple of \((\log X)^{1/a}\), the abundance statement. A common prime divisor of the legs divides \(m\), and hence \(s\) by their sum. Thus \(s=1\) ensures primitivity.

## A quantitative approach to the squared-log endpoint

For every fixed \(\varepsilon>0\) the same construction in fact gives
\[
 L-E(m,s)\ll_{s,\varepsilon}
 \frac{\sqrt m}{(\log m)^2}
 \exp\!\left((4+\varepsilon)
       \sqrt{\log\log m\ \log\log\log m}\right)
\]
with the same primitive \(s=1\) conclusion and the same \(m\in[X^c,X]\) abundance. Here and below take the arguments of the iterated logarithms sufficiently large.

To avoid committing to a fixed power loss from \(\eta,\theta<1\), let \(T=\log J\), \(U=\sqrt{T\log T}\), and prescribe the number of primes first:
\[
 n=\left\lfloor\sqrt{T/\log T}\right\rfloor,\qquad
 Y=\tfrac15\exp((T-\log 2)/n),\qquad Z=C T,\qquad Q=Y/Z.
\]
Here \(C\) is a sufficiently large absolute constant. The divisor-switch argument still applies verbatim: \(Z=Y^{o(1)}\) lies well within the Bombieri–Vinogradov range, and \(ZQ=Y\). It gives a \(q\in[Q,2Q]\), divisible by 24, with \(\gg Z/\log Y\) distinct primes below \(5Y\) in the progression. The implied lower-bound constant is absolute (the main term used only \(\varphi(24d)\le24d\)); choosing \(C\) large makes this at least \(n\). Their CRT product is at most \((5Y)^n=J/2\), so once again there is a slope \(j\in[J,2J)\).

The period saving now satisfies
\[
 (n-1)\log q
 \ \ge\ n\log(5Y)-\log(5Y)-(n-1)\log(5Z)
 \ =\ T-(2+o(1))U.
\]
In the last step both \(\log(5Y)\) and \(n\log(5Z)\) are \((1+o(1))U\). The full order is therefore at most \(J\exp((2+o(1))U)\); the Euler-product factor contributes just \(O(\log T)=o(U)\) to its logarithm. Take \(k\) the first multiple of this order at least \(J\exp((2+\varepsilon/4)U)\). As before \(\log m\asymp_s k\), and the norm excess is \(\asymp_s\sqrt m/j^2\). Since \(\log\log m=T+O_\varepsilon(U)\), the conversion to \(\log m\) gives the stated coefficient \(4+\varepsilon\) after absorbing the lower-order terms. The increasing calibration \(J\exp((2+\varepsilon/4)\sqrt{\log J\log\log J})\) ranges through all sufficiently large scales, so choosing it a small fixed multiple of \(\log X\) gives the advertised abundance.

## Many witnesses in a shrinking logarithmic height band

For fixed \(A>2\) and \(0<\beta<A-2\), put \(T=\log X\) and \(U=\sqrt{\log T\,\log\log T}\). For every sufficiently large \(X\) there are at least
\[
 \exp\!\big((A-2-\beta-o(1))U\big)
\]
distinct \(m\) with \(0\le\log(X/m)\le T e^{-\beta U}\), each carrying a nonrigid triple with
\[
 0<L-E(m,s)\ll_s \frac{\sqrt m}{(\log m)^2}\exp(2A U).
\]
This replaces a fixed lower power of \(X\) with \(X^{1-\exp(-\beta U)}\) and gives multiplicity at the same time.

Take \(J=T\exp(-AU)\) in the endpoint construction. Since \(\log J=\log T-AU\), the period bound there reads
\[
 K_j\le J\exp((2+o(1))U)=T\exp(-(A-2-o(1))U).
\]
Keep that one slope \(j\). The exact scale relation \(\log m=\kappa k+O_s(\log j)\), with \(\kappa=2\log(3+2\sqrt2)\), holds for Pell multiples \(k\) of \(K_j\) at the relevant scale. Set \(W=Te^{-\beta U}\) and choose such \(k\) with \(\kappa k\in[T-2W/3,T-W/3]\). The interval contains \(\gg W/(K_j+\log j)\) multiples separated by a sufficiently large constant times \(\log j\): take a grid step that is the first multiple of \(K_j\) above that separation. The separation ensures distinct \(m\) despite the uniform \(O_s(\log j)\) remainder, and \(W\gg_s\log j\) ensures the target band. The usual excess bound \(\asymp_s\sqrt m/j^2\), with \(j\asymp J\) and \(\log m\asymp T\), completes the claim. Primitivity at \(s=1\) is unaffected.

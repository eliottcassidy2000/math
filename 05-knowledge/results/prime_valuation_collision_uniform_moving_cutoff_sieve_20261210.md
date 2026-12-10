# The multishift valuation law survives a moving subpower cutoff

December 10, 2026. The [fixed-cutoff CRT law](prime_valuation_multishift_collision_singular_series_address_20261210.md) requires taking density before precision. Here the same address weights hold in ordinary finite intervals while precision grows, all the way through \(y=L^{o(1)}\) for interval length \(L\). The square-root [Möbius prime-tuple detector](harmonic_collision_divisor_mobius_prime_tuple_20261210.md) is still outside this theorem.

Fix distinct offsets \(H=\{0,h_2,\ldots,h_k\}\), and put \(g=\gcd(|h_2|,\ldots,|h_k|)\). Let \(I\) be any interval of length \(L\) of possible inputs with positive translates. Make the capped valuation observations at primes \(q\le y\), with capped exponent \(\lfloor\log_q y\rfloor\). As \(y,L\to\infty\) with \(\log y=o(\log L)\), uniformly over placement of \(I\),
\[
 \#\{m\in I:\text{all addresses agree, common address }D\}
 =\frac{L}{D}\prod_{q\le y}(1-\nu_q(H/D)/q)(1+o(1)),
 \qquad D\mid g.
\]
An obstructed product gives count zero exactly once its obstructing prime is observed. In particular the total agrees with the fixed-cutoff singular-series mixture to first order, and so does the law of the common address. At least one admissible reduced tuple therefore guarantees a collision in every interval of length \(L\) of this size, not merely positive density in an asymptotically unbounded translation parameter.

More generally the displayed estimate for a *prescribed* \(D\) is uniform even in the offsets and in \(D\), for fixed \(k\), subject to the following conditions: \(D\mid g\), every prime of \(D\) is observed, each \(v_q(D)\) is strictly below the observed cap at \(q\mid D\), and \(\log y=o(\log(L/D))\) with \(L/D\to\infty\). In this version the answer is the finite product; we do not replace it by an infinite series uniformly in the offsets. For instance, the conditions hold simultaneously for all \(D\mid g\) if \(g\) is fixed and \(L\) grows.

## Why the primorial is not the actual precision limit

For a prescribed legitimate address \(D\), write \(m=D n\). By the exact deletion of the common address, the \(D\)-packet is the count of \(n\) in an interval of length \(Z=L/D\) avoiding \(\nu_q(H/D)\) residue classes at every prime \(q\le y\). For an admissible finite product, the local density \(a(q)=\nu_q(H/D)/q\) satisfies \(0\le a(q)<1\) and \(a(q)\le k/q\). The sieve-dimension upper product bound of dimension \(k\) holds uniformly in the offsets: treat \(q\le2k\) as bounded factors (each nonzero survivor probability is at least \(1/q\)), and use \((1-a(q))^{-1}\le1+k/q+O_k(q^{-2})\) at larger primes. This also gives survivor product \(\gg_k(\log(2y))^{-k}\).

For squarefree \(b\), the CRT counts the progressions hit by every prime of \(b\) with absolute error at most \(\prod_{q\mid b}\nu_q(H/D)\le k^{\omega(b)}\). Use level \(B=Z^{1/2}\) in the [fundamental lemma of the sieve, as formulated by Tao–Teräväinen](https://content.ems.press/assets/public/full-texts/serials/jems/27/4/13625437/online/10.4171-jems-1404.pdf#page=18). The relative sieve error tends to zero since \(\log B/\log y\to\infty\). The total progression error is \(O_k(B(\log(2B))^{k-1})\) by \(k^{\omega(b)}\le d_k(b)\) on squarefree integers and the elementary divisor sum bound; it is \(o(Z/(\log(2y))^k)\). This proves the asserted uniform count without needing the full primorial modulus to lie below the interval length.

For fixed \(H\) eventual capping resolves all divisors of \(g\), so summing the finite packet estimate gives the total and the asymptotic singular-series law by the fixed-tuple product convergence. At square-root precision the sieve parameter instead stays bounded with this level. The very same exact packet identity remains valid, but this proof cannot treat the approximation as asymptotically equality. No twin-prime or Hardy–Littlewood estimate is claimed at that precision.

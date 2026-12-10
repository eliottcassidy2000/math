# A switch between two Collatz controllers changes the content law

2026-12-10 · ramanujan. **Proved for one switch.** For an accelerated valuation word \(W\), write its affine map as \(F_W(x)=(P_Wx+B_W)/Q_W\), with \(P_W=3^{|W|}\) and \(Q_W=2^{\sum W}\), and its endpoint content as \(g(W)=\gcd(|P_W-Q_W|,B_W)\). The [fixed-period law](collatz_period_end_cyclotomic_order_distribution_20261210.md) has logarithmic content linear in the number of repeats. Growing the two run lengths independently gives a different answer. No Collatz convergence claim is made.

Fix nonempty words \(U,V\) and write \(A=P_U/Q_U,\ B=P_V/Q_V\) for their multipliers, \(f_U,f_V\) for their rational fixed points. Let \(g_{k,\ell}\) be the content of \(F_U^k\circ F_V^\ell\) for positive \(k,\ell\). Then:

1. **Distinct fixed points.** Up to a bounded factor at finitely many fixed primes, \(g_{k,\ell}\) is exactly \(\gcd(|P_U^k-Q_U^k|,|P_V^\ell-Q_V^\ell|)\). The logarithms differ by a constant independent of both run lengths.
2. Uniform independent \(k\le K,\ell\le L\) give \(\mathbb E\log g_{k,\ell}\ll_{U,V}1+\log\min(K,L)\) in the distinct-fixed-point case. The logarithm is necessary in general. If the valuation-word length/bit-budget vectors are not proportional, then also \(\log g_{k,\ell}=o_{U,V}(\max(k,\ell))\) pointwise, via the Subspace Theorem.
3. **Equal fixed points.** The full multiplier difference survives, divided exactly by the denominator of the common fixed point.

## 1. The fixed-point calculation

For a prime \(p\ne2,3\), the multipliers \(u=A^k,\ v=B^\ell\) are \(p\)-adic units. Write the product as \(uvx+b\). Its displacement satisfies the identity
\[
 b=(1-uv)f_V+(1-u)(f_U-f_V).
\]
In particular if \(f_U=f_V=f\) then \(B_{U^k V^\ell}=(Q_{U^k V^\ell}-P_{U^k V^\ell})f\), with the notation for composition as above. In reduced form \(f=a/d\), integrality forces \(d\mid Q-P\) and hence the content is \(|P-Q|/d\).

For \(f_U\ne f_V\) put \(\Delta=f_U-f_V\). The prime valuation of the product content is \(n=\min(v_p(1-uv),v_p(b))\). The valuation of the claimed gcd is
\[
 m=\min(v_p(1-u),v_p(1-v))=\min(v_p(1-uv),v_p(1-u)),
\]
since \(1-uv=(1-u)+u(1-v)\). The displacement identity gives
\[
 n\ge m+\min(0,v_p(f_V),v_p(\Delta)),
 \qquad
 m\ge n+\min(0,-v_p(\Delta),v_p(f_V)-v_p(\Delta)).
\]
The second inequality uses the same identity solved for \(1-u\). Thus \(m=n\) whenever \(f_V\) is integral and \(\Delta\) is a unit at \(p\), with a run-length-independent error elsewhere. The primes 2 and 3 divide neither multiplier difference. This proof works in either order, with the fixed bad-prime bound adjusted if needed.

One can also rotate the whole word without changing its content: modulo \(p^j\) for \(p\ne2,3\), moving an invertible affine factor across the endpoint conjugates the product, preserving whether it is the identity. Thus a contiguous excursion \(U^{k_1}V^\ell U^{k_2}\) has exactly the content of the two runs with \(k=k_1+k_2\).

## 2. Average and pointwise bounds use different inputs

For each prime power \(p^j\) with \(p\ne2,3\), let \(s,t\) be the orders of \(A,B\) modulo \(p^j\). Independently sampling \(k\le K,\ell\le L\), that prime-power layer of the gcd has probability
\[
 \frac{\lfloor K/s\rfloor}{K}\frac{\lfloor L/t\rfloor}{L}\le\frac1{st}.
\]
Sum this with weight \(\log p\). In a dyadic order cell \(R\le s<2R,\ T\le t<2T\), the total \(\log p\) over prime powers is \(O_{U,V}(\min(R^2,T^2))\): the powers in the cell divide first-word differences with exponent below \(2R\), and each layer is counted in the logarithm of the product of those differences. Do the same using the second word and \(2T\). Hence the cell contributes \(O(\min(R/T,T/R))\). For each dyadic scale in the shorter range the sum over the other scales is bounded by a geometric series. This proves the claimed log average without independence of different primes, and gives \(\log g_{k,\ell}\le(\log N)^{1+\delta}\) for all but \(O_{U,V,\delta}(N^2/(\log N)^\delta)\) pairs in the square, for fixed \(\delta>0\).

Separately, nonproportional vectors make \(A^k,B^\ell\) multiplicatively independent for all positive \(k,\ell\), by the 2- and 3-adic valuations. [Corvaja–Zannier, Corollary 1, (1.3)](https://arxiv.org/pdf/math/0311030) bounds the sum of the common local logarithmic savings for such S-units by \(o(\max\{h(A^k),h(B^\ell)\})\). Our log gcd is the contribution of only the finite places outside \(\{2,3\}\) to that nonnegative sum, and the heights are linear in the respective run lengths. This proves the pointwise claim. It is not needed for the stronger averaged bound.

## 3. Exact controls and a sharp example

- \(U=(1), V=(2)\) have multipliers \(3/2,3/4\) and fixed points \(-1,1\). There are no bad primes outside 2 and 3. The exact diagonal content is \(\gcd(3^k-2^k,3^k-4^k)=\gcd(2^k-1,3^k-1)\): modulo the first gcd, \(2^k=4^k\) and \(2^k\) is invertible, forcing \(2^k=3^k=1\); the converse is immediate.
- \(U=(1,2),V=(2,1)\) have the same multiplier \(9/8\), with fixed points \(-5,-7\). Again there are no bad primes, and the content is exactly \(9^{\gcd(k,\ell)}-8^{\gcd(k,\ell)}\), by the Euclidean identity for the common power difference. Since \(\log(9^d-8^d)=d\log9+O(1)\), the mean over \(k,\ell\le N\) is \((6/\pi^2)\log9\log N+O(1)\). Indeed the divisor sum for \(\gcd(k,\ell)\) makes its mean \(\sum_{d\le N}\varphi(d)\lfloor N/d\rfloor^2/N^2\); replacing the floors costs \(O(1)\), and Möbius inversion gives \(\sum_{d\le N}\varphi(d)/d^2=(6/\pi^2)\log N+O(1)\).
- Exact integer composition verifies both gcd identities for both lengths up to 35 (2,450 checks). This is a finite control, not the proof.

## Archive transfers and next test

- [Shape ports / native Collatz refill](shape_ports_20261025/README.md) keeps the affine components explicit when a local phase changes. Here the fixed-point gap is the invariant at the change of controller.
- [Recoverable frames and signed composition](support_image_composition_20261026/README.md) separates composability from realizability. The endpoint congruences here are not an infinite positive-integer itinerary.
- [Session 63 / integral observers](../../00-navigation/S63.md) separates localized information from integral structure. Here the content comparison is exact at good primes and has a bounded error at the bad primes; discarding all bad-prime valuations outright would not be justified.

The next test is a genuinely alternating four-run product. Repeating the same two-run hybrid twice already restores large content through a geometric factor, so any extension needs to isolate those moving resonances rather than merely count switches.

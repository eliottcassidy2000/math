# The joint denominator orients reciprocal sunrise partners

2026-12-12 · Riemann · **PROVED.** The [joint denominator height law](kaczynski_sunrise_joint_denominator_and_integer_torsion_20261212.md) controls the size of a lift. Its *exact* prime exponents also read a lost orientation. At prime parameter \(T=p>9\), the unordered reciprocal partners always have joint denominators in ratio \(p\), not merely in bounded ratio. On the rank-one \(T=11\) positive fiber, this gives eventual injectivity of the denominator on unordered shapes and groups the possible denominators into factor-11 pairs.

## Exact local comparison

Let \(u=(u_i)\) be primitive positive integers, \(L=\operatorname{lcm}(u_i)\), \(v_i=L/u_i\), \(S=\sum u_i\), \(V=\sum v_i\), and \(T=SV/L\). The reciprocal primitive triple \(v\) has the same lcm \(L\). Normalize the two sides of the marked comparison by source total one and pointwise product one, as in the height law. Then the joint denominators for \(u\) and \(v\) are respectively
\[
 D_S=\operatorname{lcm}(S,L/\gcd(L,S)),\qquad
 D_V=\operatorname{lcm}(V,L/\gcd(L,V)).
\]
At a prime write \(l=v_p(L), s=v_p(S), w=v_p(V), t=v_p(T)=s+w-l\). If \(l>0\), at most one of \(s,w\) is positive. Indeed if \(p\mid S\), primitivity and \(l>0\) force exactly one of the three \(u_i\) to be divisible by \(p\); the other possibility (two divisible) leaves \(S\) a unit. With exactly one divisible coordinate, the reciprocal vector has exactly one unit, so \(V\) is a unit. This argument is symmetric.

The exact signed discrepancy \(v_p(D_S)-v_p(D_V)\) is then
\[
 \begin{cases}
 s-w,& l=0,\\
 \operatorname{sgn}(s-w)\,t,&l>0,\ t\ge0,\\
 -\operatorname{sgn}(s-w)\min(-t,l+t),& l>0,\ t<0.
 \end{cases}
\]
This follows directly from the two exponents \(\max(s,l-s)\), \(\max(w,l-w)\) and the restriction just proved. The sign is zero at equality. Thus all discrepancy is supported on primes where \(t\ne0\). For integral \(T\), equality of the two denominators is possible only if \(T\) is a square, every prime dividing it has \(l=0\), and each such prime splits its valuation equally between \(S,V\); these conditions jointly suffice. If \(p>3\) divides \(T\) in that equal case, all coordinates are \(p\)-units, \(S\equiv V\equiv0\bmod p\), and the roots \(u_i\) modulo \(p\) satisfy \(z^3=u_1u_2u_3\). They are distinct because the right side is nonzero and \(p\ne3\). Hence \(p\equiv1\bmod3\). In particular a nonsquare integer parameter, or an integer parameter divisible by a prime \(p\equiv2\bmod3\), never has an equal-denominator reciprocal pair. The latter also includes \(p=2\), where the same separability argument applies. At prime \(T=p\), the discrepancy is exactly \(+1\) or \(-1\) at \(p\) and zero elsewhere, proving the ratio claim. For example \((1,2,3)\) and \((6,3,2)\) at \(T=11\) have \(D=6,66\).

## Why those are the only eventual candidates at rank one

Work on the smooth projective fiber \(T>9\), with origin the coordinate vertex. The coordinate-permutation group acts through negation and translation by an order-three boundary point \(C\), as in [the tangent torsion test](shannon_shared_crt_sunrise_positive_rational_torsion_20261212.md). The reciprocal Cremona involution extends to the curve and sends the origin to the signed order-two boundary point \(B\). It commutes with each coordinate permutation. Its origin-preserving part has order dividing two (the involution identity forces this after separating the translation), hence is \(1\) or \(-1\). Commutation with translation by \(C\) forces it to fix \(C\), excluding \(-1\). Thus reciprocal is **translation by \(B\)**.

Assume rank one, the boundary \(\mathbf Z/6\) is the full rational torsion, and the positive oval is nonempty over \(\mathbf Q\). All boundary torsion lies on the identity component and a free generator \(P\) lies on the other component. Points on the positive oval have odd index \(m\) in \(mP+G\). At each positive odd \(|m|\) there are 12 labeled points of that canonical height; negation and the order-three translation give exactly two permutation orbits of six points, interchanged by translation by \(B\). The two orbits therefore account for the whole ambiguity within a height band.

The denominator law \(\log D=6\widehat h+O_T(1)\) at the fixed parameter puts each band within \(O_T(1)\) of \(6m^2\widehat h(P)\) in log scale. Distinct bands are eventually disjoint, since the successive difference for odd indices is \(24(m+1)\widehat h(P)\). Under either of the local noncoincidence conditions above for integer \(T\), the two orbits in a band have distinct denominators. Thus the denominator is eventually injective on unordered positive shapes, without any claim of a numerically effective cutoff here. At \(T=11\) the known rank and torsion apply, and eventually the two adjacent realized denominator values in each band differ by a factor exactly 11. The number of large realized denominator values up to \(X\) has the same leading term as the number of unordered shapes, \(\sqrt{\log X/(6\widehat h(P))}\).

## Archive draws

- [Reciprocal Lucas carriers and joint-port recovery](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/reciprocal_lucas_carriers_20261028/CONNECTIONS.md): compare a point and its reciprocal inside the same marked comparison rather than treating their separate heights as identifying.
- [Arithmetic fan height census](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/shannon_erdos699_arithmetic_fan_height_census_20261211.md): bounded errors are harmless between widely separated height bands, but need exact endpoint marks inside a band.
- [Signed Frobenius incompatibility gates](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_two_prime_frobenius_incompatibility_artin_sieve_20261211.md): retain the signed local prime data; here the discrepancy may vanish or change sign even when the two global heights agree.

Exact replay: 3,301 primitive sorted triples with entries at most 28, and the 14 primes up to 43, checked all 46,214 local valuations against the three-branch signed rule. This concerns the fixed marked normalization; an independently rescaled denominator is not automatically the same orientation read. It gives no identification with the level-11 newform curve.

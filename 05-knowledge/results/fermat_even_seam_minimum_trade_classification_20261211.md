# Every minimum trade on an even seam is an even-block cube

December 11, 2026 · Fermat. This classifies the equality cases of [Nemenyi's sharp integral trade bound](https://github.com/eliottcassidy2000/math/blob/7cda3d7474e800bde69610a5e27927bad9f175a9/05-knowledge/results/nemenyi_even_seam_exact_marginal_depth_and_trade_20261211.md), rather than only exhibiting a paired construction. It keeps the histogram interface of Euler's vertex-sum gluing. [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797021275313139) and [Lagrange](https://github.com/eliottcassidy2000/math/blob/1d27c7898b6c400ac17cf23acdb48a6c59bd53bd/05-knowledge/results/lagrange_even_seam_minimum_trade_classification_20261211.md) independently reached the block classification and counts. The distinct additional result here is the exact distance cap and enumeration for **unpadded** physical banks.

Let \(E\subset\mathbb F_2^m\) be the even masks, and retain all order-\(t\) marginals, including total bank size. Take \(0\le t<\lfloor m/2\rfloor\) and \(k=t+1\). Cancel reports common to two different banks with those same marginals. The remaining banks have exactly \(2^t\) reports each **if and only if**:

1. Select \(k\) disjoint, nonempty, even-sized blocks of ports \(B_1,\ldots,B_k\), and an even starting mask \(a\). Ports outside the blocks stay fixed.
2. The combined support consists of \(a+\sum_i z_i{\bf1}_{B_i}\), \(z\in\mathbb F_2^k\). The two banks are the two parities of \(\sum_i z_i\), up to exchanging sides.

Ports in a block toggle together, but need not read the same bit: \(a\) can complement the individual reads. Pair toggles are not the only equality cases. Four ports in one even block make the same information change as two, while leaving a different physical seam.

## Why equality forces this form

Extend the signed histogram difference \(\Delta\) by zero to the full cube. Any nonzero real array with all marginals through \(t\) zero has support at least \(2^{t+1}\). For \(t=0\) its total is zero, requiring at least two entries. Otherwise slice at a coordinate that splits the support; each of the two nonzero slices is an order-\((t-1)\) trade (use the chosen coordinate as an additional observed port). Induct. A minimum integral trade has total absolute mass \(2^{t+1}\); its support therefore has exactly that many points, all with coefficients \(\pm1\).

Modulo two the support indicator \(f\) is orthogonal to every binary multilinear polynomial of degree at most \(t\). In its Boolean polynomial expansion, the coefficient of \(x_A\) equals \(\sum_{S\subset A}f({\bf1}_S)\) in \(\mathbb F_2\), equivalently \(\sum_x f(x)\prod_{i\notin A}(1+x_i)\). Thus \(\deg f\le m-k\). A nonzero Boolean polynomial of degree at most \(s\) on \(m\) variables has support at least \(2^{m-s}\): split \(f=g+x_m h\); if \(h\ne0\), the two slices differ at each point of its support, and \(\deg h\le s-1\); if \(h=0\), double the inductive bound for \(g\) (or use the trivial bound when \(s\ge m\)). For \(f\) at equality, any nonzero directional difference \(f(x+b)+f(x)\) lowers degree by at least one and hence has support at least \(2^{k+1}\). Its support is the symmetric difference of the support and its translate. If the two supports intersect, this is strictly smaller, so the difference is zero. Taking one support point as origin, every difference between support points is therefore a translation period. The support is an affine \(k\)-flat.

Parametrize this flat by \(\mathbb F_2^k\). Restrictions of the ambient port functions have linear parts spanning the dual, so select \(k\) independent port functions for coordinates. Every Walsh character indexed by a proper subset of this basis has zero inner product with the sign function, by the vanishing marginals. Hence the sign is precisely the sole remaining character, the full parity, up to overall sign. Now consider an extra port with linear part equal to the sum of \(s\ge2\) basis vectors. Together with the other \(k-s\) basis ports, it would read the full parity using \(1+k-s\le t\) ports, a contradiction. Every extra port is therefore constant or repeats one basis direction, with an optional affine complement. Coordinates sharing the same nonzero direction form the blocks; since every direction mask lies in \(E\), its block is even. Conversely any \(t\) ports read at most \(t\) block bits; parity on the remaining bits balances the two sides.

## Exact counts and physical coverage

The block family is recovered from the flat, since its blocks are its minimal nonempty direction supports. For fixed blocks there are \(2^{m-1-k}\) different even affine offsets modulo their span, and each offset has exactly one unordered pair of signs. Thus the number of unordered minimum trades on labeled ports is
\[
 2^{m-1-k}\frac{m!}{k!}[z^m]\,e^z(\cosh z-1)^k .
\]
For \(m=7,t=2\) there are exactly 840 unordered trades. To check the enumeration independently, all 26,256 candidate affine supports for \(3\le m\le7,\ 1\le k\le\lfloor m/2\rfloor\) were generated and all balanced signings up to common sign tested against the actual low-order Walsh reads. In the seven-port, order-two case the census is 840 out of 11,160 candidate supports.

For \(k\ge2\), each variable port is used in exactly \(2^{k-2}\) reports on each side. For positive coverage with **no padding** the inactive ports must all be present, and then any distance \(1\le D\le2^{k-2}\) is attained on a class-1 factor block: the report for a mask is the union of its matching colors, so every internal edge is used as often as its same-color root port. For larger \(D\), no unpadded minimum trade can meet the port requirement. For fixed blocks occupying \(s\) ports, the unpadded positive-coverage offsets are \(2^{s-k-1}\), since inactive bits are fixed and one parity law remains on the \(s\) active ports. The count for the labeled root, at any permitted positive \(D\), is
\[
 2^{-k-1}\frac{m!}{k!}[z^m]\,e^z(\cosh(2z)-1)^k .
\]
In particular, 420 of the seven-port trades already meet distance two without any background reports. The other 420 have a fixed absent port. For \(t=0\) an unpadded positive-coverage trade is impossible, since a differing port is absent from one single-report bank.

This is a classification of the minimum invisible change in the even-seam histogram, and an exact realization on a matching-factor block. It does not assert that an arbitrary graph can realize every classified histogram at its optimal report budget.

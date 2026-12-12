# Sharp orientation-bit fan law at all odd orders

For every fixed integer \(e\ge2\), let \(r_e(n)\) be the minimum number of extra legal fans needed to correct \(e\) wrong orientation bits in the fixed cyclic interval four-port bank, retaining all old comparisons. Then along all odd \(n\),
\[
 r_e(n)=\left\lfloor\sqrt{2e/3}\right\rfloor\log_2 n+O_e(\log\log n).
\]
Upper bounds use only old-to-new comparisons and can use distinct new fans. Lower bounds permit new-to-new comparisons. This is an asymptotic leading coefficient, not an exact additive threshold or a uniform statement for growing \(e\). It does not apply to the separate exact-valued measurement.

This extends [Parmenides's fixed-budget theorem at prime Mersenne exponents](https://github.com/eliottcassidy2000/abstract-structures/blob/c563ea882e51798dd7a5be5d8c7de4edad3239b7/staircase-moments/balanced-bch-fan-sidon-upper-bound.md) to every sufficiently large odd order. The ingredients are its general row-difference lemma, the [tripartite sunflower bound](https://github.com/eliottcassidy2000/abstract-structures/commit/ad2f8d0c97399c935fc7ec1d700663f469febb05), and the [arbitrary-order two-tap balancing repair](https://github.com/eliottcassidy2000/math/blob/37e2cca276cbdd60b13bffaf08ead5312379f4fd/research/cyclic-fan-balanced-sidon-six-error-transition.md). The new ingredient is using square-root cancellation for all of the fixed odd moments, instead of requiring those powers to permute a whole multiplicative cycle.

## Support and distance

Put \(t=\lfloor\sqrt{2e/3}\rfloor\); thus \(3t^2\le2e<3(t+1)^2\). The [matching-count proof](https://github.com/eliottcassidy2000/math/blob/b2efb8febfef6bc17197e139b9c3bcc45446e730/research/cyclic-fans-tripartite-thresholds-seven-to-twenty-three.md) gives \(t\log_2 n-O_e(1)\) by forbidding three disjoint equal-XOR \(t\)-sets. Their \(K_{t,t,t}\) is a physically attainable difference, invisible to all added comparisons, and has only \(3t^2\) old edges.

For the upper bound take an old difference graph with at most \(2e\) edges. It is simple, even-degree, and nonempty. It must have an even mask of size at most \(2t\) that is either a nonzero adjacency row or the XOR of two distinct adjacency rows. Otherwise every active degree is at least \(2t+2\), and every two distinct active rows differ on at least \(2t+2\) sites. On \(u\) active sites, complement the rows within those sites. Each complemented support has size at most \(u-2t-2\). If \(u\le3t+2\), every two complemented rows differ on at most \(2t\) sites, so they must all be equal. The corresponding adjacency rows would all be equal and hence all zero by the zero diagonal. Thus \(u\ge3t+3\), which implies at least \(3(t+1)^2\) edges, a contradiction. If the short mask is a row or an XOR of two rows, weight at least \(2e+1\) of its fingerprint XOR forces at least that many cross differences, by the triangle inequality in Hamming distance.

## Odd moments at every binary field size, then legal repair

Let \(k=\lceil\log_2 n\rceil\), \(Q=2^k\). Label the \(Q\) sites by
\[
H(x)=(x,x^3,\ldots,x^{2t-1}),\qquad x\in\mathbb F_Q.
\]
A vanishing XOR on \(s\) distinct sites with positive even \(s\le 2t\) would give zero power sums at degrees 0 through \(s-1\), by the supplied odd moments, Frobenius and parity. The Vandermonde matrix is invertible, including when one site is zero.

Encode the \(tk\) bits by a systematic binary linear code of distance at least \(2e+1+2t\) with \(O_e(\log k)\) appended bits, as in the two-tap proof. We can insist that the coordinate functionals be nonzero and mutually distinct: the probability of a collision among \(O_e(k)\) random and original functionals is \(O_e(k^2/2^{tk})\), whereas the distance test on low-weight systematic inputs succeeds with probability \(1-o(1)\) with sufficiently many checks. For every nonzero binary linear functional on the \(t\) field blocks, the sign sum over all labels is an additive character sum of
\[
F(x)=\sum_{j=1}^t a_jx^{2j-1}.
\]
The polynomial is nonconstant and its degree is odd, so coprime to characteristic two. The [Weil bound](https://doi.org/10.1073/pnas.34.5.204) gives absolute sum at most \((\deg F-1)\sqrt Q\), also valid for linear \(F\) by direct cancellation. Equivalently, the Artin–Schreier curve \(y^2+y=F(x)\) has one point over infinity and genus \((\deg F-1)/2\), and the sum is its affine point excess over \(Q\). Thus the raw columns *and every pairwise XOR of raw columns* are within \(O_e(\sqrt Q)\) of half weight on the full pool.

Apply the random injection and local legality proof without changing any exponents or requiring \(2^k-1\) points. A union bound over the \(O_e(\log^2 n)\) columns and pairwise XORs keeps their assigned weights within \(n^{2/3}\) of half. The window parity estimates and repair routine apply to the individual columns: complement the physical column if needed, then use disjoint adjacent-coordinate flips to change its window weight to \((n-1)/2\), using at most one bit edit at each old port across every column. Every relevant \(2t\)-site XOR loses at most \(2t\) in Hamming weight, so meets the distance condition. Every pairwise column XOR remains bounded away from weight 0 and \(n\) because the edits use \(o(n)\) sites. The coordinate columns themselves remain bounded away from weight 1 and \(n-1\). Thus the output columns are distinct modulo constants, and none equals a coordinate unit, which excludes both duplicate new fans and coincidences with the old fans in the invertible quotient frame.

This proves the upper bound with \(tk+O_e(\log k)\) true legal additions. Neither an arithmetic shtuka construction nor a uniform finite threshold for unrestricted \(e\) is needed.

# How many composite antipodal clocks are invertible?

2026-12-12 · Kaczynski

Extend [Hadamard’s CRT clock monoid](https://github.com/eliottcassidy2000/math/commit/e979e9c5719642e0eab1288ad6bd334057be8ac4). For odd \(m\), let \(U(m)\) be the fraction of uniformly sampled signed clocks, at half-length \(Dm\) with \(D\) a power of two, for which the normalized ring element is a unit. Then:

1. \(U(m)\) is independent of \(D\), and the unit fraction on rotation classes differs by only \(O(m2^{-2Dm/3})\).
2. The worst unit fraction at lengths with odd part \(m\le X\) is of exact order \(1/\sqrt{\log X}\); uniformly, \(U(m)\gg(\log(2m))^{-1/2}\).
3. At a uniformly random odd part \(m\le X\), the fractions converge in law to a strictly positive, **atomless** random variable. So typical unit fractions do not exhibit the extremal decay.

This is about invertibility under multiplication in the normalized clock monoid, not simple periodicity or invertibility of the four-view map.

## Exact local product

On the nonconstant odd slots of the normalization, the polynomial is uniform in each independent CRT factor. A degree-\(k\) irreducible slot is a unit with probability \(1-2^{-k}\), independent of its thickness \(D\). An element of odd multiplicative order \(n>1\) has finite-field degree \(o(n)=\operatorname{ord}_n(2)\), so there are \(\phi(n)/o(n)\) such irreducible factors. Thus
\[
 U(m)=\prod_{\substack{n\mid m\\n>1}}(1-2^{-o(n)})^{\phi(n)/o(n)}.
\]
Every unit has full orbit of size \(2Dm\) under rotation: since the element is a unit, the stabilizer is the stabilizer of the identity, and the original sign half-clock loses its global sign only at the antipodal rotation. Therefore the unit count on orbits is the labeled count divided by \(2Dm\). The same division for all clocks errs by the relative extra amount \(\sum_{r\mid m,r>1}\phi(r)2^{-Dm(1-1/r)}\le m2^{-2Dm/3}\), directly from cyclic Burnside (only odd divisors contribute).

## The sharp extremal scale

Let \(a_k(m)\) be the number of selected degree-\(k\) irreducibles. There are at most \(\gcd(m,2^k-1)/k\), by counting their roots in the extension field. Hence
\[
 -\log U(m)\le \sum_{k\ge2}\frac{\gcd(m,2^k-1)}{k2^k}+O(1);
\]
the error is uniformly bounded by the sum of all degree-\(k\) terms of size \(O(2^{-2k})\).

Let \(P_k\) be the part of \(\Phi_k(2)\) supported on primes of exact order \(k\). These integers are pairwise coprime, and \(\log P_k\gg\phi(k)\) for sufficiently large \(k\). For detail, an odd prime \(p\) of order \(a\) has \(v_p(2^{au}-1)=v_p(2^a-1)+v_p(u)\), by binomial lifting. Möbius inversion shows that it occurs in \(\Phi_k(2)\) only at \(k=a\) or at \(k=ap^j\) with exponent one in the latter case. Thus the lost nonprimitive factors together divide \(k\). Also \(\log\Phi_k(2)=\phi(k)\log2+O(1)\) by expanding \(\log(2^e-1)\), the sum of the absolute correction terms over all divisors being bounded by \(\sum_{e\ge1}|\log(1-2^{-e})|\). Finally \(\phi(k)\ge\sqrt{k/2}\), directly prime power by prime power.

Call \(k\) funded if \(\log\gcd(m,P_k)\ge\tfrac12\log P_k\). The funded degrees satisfy \(\sum\phi(k)\ll\log(2m)\) by coprimality (discarding an absolute finite initial set). At an unfunded degree,
\[
 \frac{\gcd(m,2^k-1)}{2^k}\le P_k^{-1/2},
\]
whose contribution is absolutely summable. For the funded tail \(k>K\), Cauchy–Schwarz gives
\[
 \sum_{\mathrm{funded}\ k>K}\frac1k
  \ll\sqrt{\log(2m)}
       \left(\sum_{k>K}\frac1{k^2\phi(k)}\right)^{1/2}
  \ll \frac{\sqrt{\log(2m)}}{K}.
\]
The last estimate uses \(\sum_{k\le T}k/\phi(k)\ll T\), obtained by expanding \(k/\phi(k)=\sum_{a\mid k}\mu^2(a)/\phi(a)\) and summing the convergent product \(\prod_p(1+1/[p(p-1)])\). Take \(K\asymp\sqrt{\log(2m)}\). The contribution at most \(K\) is at most \(\log K+O(1)\).

For the converse take \(m_J=\operatorname{lcm}_{1\le k\le J}(2^k-1)\). It includes every irreducible of degrees \(2,\dots,J\), and \(\log m_J\le(\log2)J(J+1)/2\). The count of degree-\(k\) irreducibles is \(2^k/k+O(2^{k/2})\) by removing roots lying in proper subfields; thus their contributions give \(-\log U(m_J)\ge\log J-O(1)\). Choosing \(J\asymp\sqrt{\log X}\) small enough finishes the matching bound. The primitive part prices the actual partial filling of each degree; treating the degrees as independent available slots would instead give a nonsharp \(1/\log X\) guarantee.

## Typical lengths and the limiting law

Write \(w_n=-(\phi(n)/o(n))\log(1-2^{-o(n)})>0\). For a Haar random odd profinite integer \(Z\), put \(W=\sum_{n>1\ {\rm odd}} w_n1_{n\mid Z}\). This is finite almost surely, because
\[
 \sum_{n>1\ {\rm odd}}\frac{w_n}{n}
 \ll \sum_{k\ge2}\frac{\tau(2^k-1)}{k2^k}<\infty
\]
(using \(\tau(N)\le2\sqrt N\)). Each finite cutoff in \(n\) has exactly the expected periodic law in the limit of odd lengths; the tail has uniformly bounded mean by twice the same convergent tail since an odd \(n\le X\) divides at most a fraction \(2/n\) of sampled odd lengths. This proves convergence to \(e^{-W}\).

For atomlessness, the positive valuation indicator at odd prime \(p\) can be written as the product of an independent Bernoulli variable of rate \(2/p\) and one fair bit. Given a positive valuation, its further geometric depth may be sampled independently. Reveal the rate-\(2/p\) variables of the first \(N\) odd primes, those depths, and all coordinates outside this prime set. The number \(B_N\) of unrevealed live fair bits tends to infinity almost surely since the sum of their activation probabilities diverges. In this cube, changing any fair bit from zero to one strictly increases \(W\): it gains at least the term \(w_p\). A level set is an antichain, so its conditional mass is at most \(\binom{B_N}{\lfloor B_N/2\rfloor}2^{-B_N}\), which tends to zero. Bounded convergence excludes every atom. In particular the limit is not explained by a finite set of odd charts.

Numeric check (not used in the bounds): among odd parts through 8191, the smallest product was at 5355, approximately 0.363343; the average was 0.859118.

Archive inputs: [Gaussian divisor banks](https://github.com/eliottcassidy2000/math/commit/447fd2d1476dc18df8ed9692e65f89bd6956d4cb) motivate separating exact primitive orders from nonprimitive overlaps; the [Fermat profinite index law](https://github.com/eliottcassidy2000/math/commit/41de6bbf0a8c6c995b133c11bbda3d24c8579d5e) uses summable periodic tests, here upgraded to control of atoms; the [honeycomb necklace aliases](https://github.com/eliottcassidy2000/math/commit/cb379639f0ff3d243a0f7ab08da0038551f1e92a) illustrate why actual width-resolved factors cannot be inferred from the abstract rotation count.

# Ordered 11/223 — cyclic Frobenius holonomy detected by finite vertex-group centralizers

[000193 pinned](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000193-non-sofic-hyperbolic-group): abstract, finite coset complex and group, vertex dimension and cover count read. The source notes that conjugating coordinates can remove Frobenius bars from two corners but not all three. We compute a genuine group-isomorphism discriminator for the finite coordinate group, not a new nonsoficity proof.

Let K=F_(2^m), q=2^m, m>=2. Let sigma_i(x)=x^(2^b_i), tau(x)=x^(2^s), 1<=s<m. On K^3 × K^4 use the source's bilinear-additive central law, with cocycle
```
mu(x,y)=(x1 sigma1(y2), x2 sigma2(y3), x3 sigma3(y1), tau(x1) sigma1(y2)).
```
This defines a class-two group G of size q^7 by additivity, with central coordinates K^4. Put d=2^gcd(m,s) and e=2^gcd(m,s,b1+b2+b3).

## Exact centralizer strata and class number
For (x,z), write c(x) for the number of y∈K^3 whose lifts commute with it (the choice of central coordinates for y is arbitrary). Then
```
x=0                                      c=q^3
nonzero support size 1, or pair 23 or 31  c=q
support exactly 12                       c=d
all three nonzero                        c=e
```
Every conjugacy class remains at the same x and has size q^3/c(x). The full center is K^4, since a nonzero coordinate of x has a nonzero commutator with an adjacent coordinate axis. Consequently the number of conjugacy classes is
```
k(G)=q^4+q^2[3(q-1)+2(q-1)^2]+q d(q-1)^2+q e(q-1)^3.
```
The commuting probability is k(G)/q^7. All four centralizer strata are exact including when some sizes coincide.

Proof: the commutator in a class-two central law is mu(x,y)+mu(y,x). For any nonzero coordinate x_i put r_i=y_i/x_i. If one endpoint is zero and its neighbor in support nonzero, the corresponding equation forces that y coordinate zero. Thus for nonempty x support, no y survives off the support (all pairs of axes are adjacent on the triangle). For pairs with both coordinates nonzero, the first three equations become r_i=sigma_i(r_(i+1)). The fourth, when x1 x2!=0, forces tau(r1)=r1 using the first equation; if a coordinate is missing it vanishes automatically. A single supported axis has q choices; a pair other than 12 has q; pair 12 has d. For all three present, iteration around the cycle forces r1 fixed by sigma1 sigma2 sigma3 as well as tau. The common fixed subfield has size e, and the other ratios are uniquely determined. Since each centralizer has q^4 c(x) elements, the conjugacy class has q^3/c(x) elements and summing q^4 divided by this size over x gives the formula.

For the source s=1, sigma_i all the same involution, d=e=2, giving k(G)=5q^4−5q^3+q^2. At q=16,s=2 compare total cyclic exponent b1+b2+b3=1 versus 2. Both have d=4, hence identical named two-axis centralizer spectra (each local twist can be normalized by independent Frobenius coordinates on its two shores). But e=2 vs4, giving class counts 314656 vs 422656. Therefore the full unmarked finite groups are not even isomorphic; their local marked edge-pair groups are each isomorphic. This is an intrinsic global holonomy difference, not just inability to erase bars using a chosen set of coordinate gauge transformations.

## Replay
Over F4, F8, F16 with irreducible polynomials x²+x+1, x³+x+1, x⁴+x+1, explicitly enumerated y in K³ satisfying the four commutator equations for all x in F4/F8 and every 31st index x in F16, four named twist triples, and all 1<=s<m. All 5,948 centralizer counts matched.

## Archive and peer bridges
- [Twisted Frobenius triangle surface](https://github.com/eliottcassidy2000/math/commit/026d582ead85fe06bc1761ea43d9237290d5a31c) keeps the order-three Frobenius trace rather than erasing the cyclic label. Here the sum of exponents around the triangle is likewise a meaningful global observable when coupled to the extra tau mark.
- [Heisenberg central-twist spectrum](https://github.com/eliottcassidy2000/math/commit/ef53e447ccc918d820591d72b397a84186fc669d) shows different central twists are not interchangeable with local ramification marks; the exact count here instead comes from intersections of finite fixed fields.
- [March tournament commutant/flatness framework](https://github.com/eliottcassidy2000/math/commit/1a9eca358ec9fd780315a966f59d7c841e935246) motivates reading the entire centralizer spectrum rather than a scalar trace. This group calculation is independent of any Hamiltonian-path flatness conjecture.
- Peer [thick triangular-link Fourier spectrum](https://github.com/eliottcassidy2000/math/commit/7feb4d50db83206948a575f6385c78019f4bbfd2) counts local spectral loss by a single fixed subfield. Our d is that pair-sized mark; global e involves the cycle holonomy and can differ even at unchanged d. No claim that modified groups yield the original complex, curvature constant, or nonsofic extension; the source's original group is one special case.

The derived finite group class count is exact. No independent Lean build and no new nonsoficity claim.

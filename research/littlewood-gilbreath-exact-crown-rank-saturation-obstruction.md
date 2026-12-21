# Exact crown multiplicity: the rank bound misses at prime-plus-one size

**Update:** the exact 14-label width is now **15**, by the [synchronized seven-clock construction](https://github.com/eliottcassidy2000/math/blob/9bfeb5ca6967512eb3f1a17529a7e6f2d0aeba65/research/heraclitus-gilbreath-fourteen-crown-exact-two-optimal-fifteen.md) and independently the [odd-product restriction](https://github.com/eliottcassidy2000/math/blob/4b42bb205b13f000f8f55f5a1dbbe82018548423/research/shannon-gilbreath-exact-crown14-width15-odd-product-construction.md). The [port-area formulation](https://github.com/eliottcassidy2000/math/blob/1a8086e97455da442f5f3ebd1ba52a013fc11782/research/littlewood-gilbreath-crown-port-area-and-projective-restriction.md) also removes the primality assumption on the multiplicity.

[The fixed-sum crown](https://github.com/eliottcassidy2000/math/blob/85a315a78b2fd1f85310252af5bd32cbbc2033aa/research/littlewood-gilbreath-crown-robust-width-sperner-shadows.md) has width eight for one erasure at 14 labels. [Allowing neutral labels](https://github.com/eliottcassidy2000/math/blob/eb01ec90bd78b44f33f1538a4c2a7556f27a6e52/research/hardy-gilbreath-crown-exact-two-seam-with-neutral-labels.md) gives an 18-port exact-two cover, versus 28 when every port assigns every label. The real-rank lower bound 14 can be sharpened to **15**, even with arbitrary neutral labels. This is a formal cut language, not an actual prime-gap result.

## Arithmetic balance at rank saturation

Suppose the n-label crown has an exact-q factorization using exactly n ports, with square binary incidence matrices A (left labels by ports), B (ports by right labels):
```
AB = q(J-I).
```
The diagonal-zero condition means each port's two label lists are disjoint. Since J-I is invertible for n>=2, both matrices are invertible. Write M=BA+qI. This is conjugate to qJ, hence rank one, and has diagonal q (the diagonal of BA vanishes by disjointness). It is entrywise nonnegative. A rank-one nonnegative matrix with positive diagonal has all entries positive.

Choose M=u v^T with u a primitive vector of positive integers. Because M has integer entries, Bézout applied to the entries of u shows v is also a positive integer vector. Thus u_s v_s=q, so each u_s divides q. The identities
```
A M = q J A,    M B = q B J
```
give A u=a 1 and B 1=b u, with positive integers a,b. Integrality of b follows from primitivity of u. Applying AB to the all-ones vector gives ab=q(n-1). The first identity also shows the left label list of port s has cardinality a/u_s; the right list has cardinality b u_s. Therefore any rank-saturating cover must meet the divisor and packing constraints
```
ab=q(n-1),
u_s divides gcd(a,q),
gcd_s(u_s)=1,
a/u_s + b u_s <= n for every port s.
```
When u is constant, primitivity gives u=1, so the two incidence matrices have constant row and column sums a and b respectively. When u varies, the possible label-list sizes are still governed by the divisors of q. This resembles the regularity argument for [negative Lehman pairs](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v26i3p54), but allows a general multiplier of J-I.

## Prime cap on the balanced factorization

If q is prime and n-1=ell is prime, no rank-saturating cover exists. If u=1, two positive factors of q ell sum to at least q+ell>n (also when q=ell). If u is nonconstant, some ports have u_s=1 and some q. In particular q divides a, so write a=q a'. Then a'b=ell, forcing either a'=ell or b=ell. In the first case a port with u_s=1 already has q ell left labels; in the second a port with u_s=q has q ell right labels. Each exceeds n. Thus at least n+1 ports are necessary.

At n=14, q=2 this gives **15 <= exact width <= 18**, still compared with the verified erasure-safe width 8. The rank-saturation argument uses exact counts: replacing AB by an entrywise lower bound loses the conjugate rank-one identity. That was the original bracket; the constructions linked above attain 15.

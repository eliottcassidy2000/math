# Exact even-order obstructions for the signed drift sensor

The [odd-order construction](https://github.com/eliottcassidy2000/math/blob/4bb8b86a47720eb2d607e9252ed669e488fc3cf5/research/hardy-gilbreath-signed-shell-odd-kummer-sign-readout.md) realizes every odd-order auxiliary character that kills the other named prime coordinates and gives 3 full order. For even order M, the complete obstruction is a small system of quadratic conductor tests. The maximal attainable order on 3 is **either M or M/2**, with the other named coordinates killed. Shared prime factors between M and the support do not cause any additional odd-degree obstruction.

## Compute the full relation group

Let the fixed support P have k primes and contain 3. Put K=Q(ζ_M) and L=K(p^(1/M):p∈P). For a subset S⊂P put d_S=product(S) and let D_S be the positive fundamental discriminant of Q(sqrt(d_S)), using D_empty=1. The subsets with D_S dividing M form a vector space V under symmetric difference. The [quadratic-character conductor formula](https://math.stanford.edu/~conrad/248APage/handouts/quadchar.pdf) identifies them with the support-generated quadratic subfields of K. Write r=dim_F2 V.

Indeed, if A=product p^{e_p} is an Mth power in K, choose 0≤e_p<M. Its positive real root w lies in K since K contains every Mth root of unity. The subfield Q(w) is real and is Galois over Q, being a subfield of the abelian extension K/Q. Therefore all conjugates of w are real, hence belong to {w,−w}; consequently w² is rational. This forces M|2e_p for every coordinate. When M is odd, it forces every e_p=0. For even M, all e_p are 0 or M/2. In the latter case w=sqrt(d_S) and conversely that root works precisely when D_S divides M. Thus these are *all* relations, including at support primes ramified in K.

It follows by Kummer theory that Gal(L/K), viewed as vectors t_p mod M acting on the marked radicals, consists exactly of vectors satisfying
```
sum_(p in S) t_p ≡ 0 (mod 2)   for each S⊂P with D_S|M.
```
Its order is M^k/2^r. For odd M this discussion just uses r=0 and no parity constraints.

## Which even orders actually work?

Set every t_p except t_3 to zero. If no member of V contains 3, there is no restriction on t_3 and the maximal order is M. If some member contains 3, t_3 must be even and the maximal order is M/2; every such even t_3 is allowed.

For a prime support containing 3, the obstruction has a simple explicit form. It requires 3|M, because a quadratic discriminant arising from a support subset containing 3 is divisible by 3. If also 4|M, the subset {3} works, with discriminant 12. If M is twice an odd integer, an allowed subset containing 3 must have odd product congruent to 1 mod 4; this is possible exactly when some other supported prime p≡3 mod 4 divides M, by using {3,p}. This exhausts the cases.

If d is the resulting maximal order, the vectors with t_3 of exact order d and every other coordinate zero form a conjugation-stable set of size φ(d): conjugation multiplies the character exponents by a unit. [Chebotarev](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf) gives density
```
2^r φ(d)/(M^k φ(M))
```
among rational primes, or φ(d)2^r/M^k conditional on being 1 mod M. This is a statement about rational selecting primes, not a least-prime estimate.

For the support {2,3,5}, the following explicit primes pass trial division and modular powering; the named coordinates at 2 and 5 are both one.
```
M     max order d     auxiliary Q    χ_Q(3)
6          6                 1831       1159
8          8                 2441       1319
12         6                11161       3814
24        12                16729       4942
```
For example the order-8 character can keep 7/8 of the leading signed difference despite the 2-coordinate relation sqrt(2)∈Q(ζ_8); that relation does not touch the 3-coordinate. In contrast, for order 12 the relation sqrt(3)∈Q(ζ_12) caps the signal at 5/6. More generally the bit retains 1−1/d under the [bulk and face equidistribution hypothesis](https://github.com/eliottcassidy2000/math/blob/175ee1c4f7978cbf1febfd1f60a582caadf79f05/research/gilbreath-primorial-shell-exact-sign-readout.md). The direct valuation bit modulo 27 remains exact and has a different mechanism. These are wheel-phase sensors, not estimates on primes in the Gilbreath triangle.

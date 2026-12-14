# Exact prime density of perfect odd Schur clocks

Among rational primes, the odd-order doubling clocks whose unit-orbit quotient has a perfect Schur matching have natural density **7/144**. The literal cube-root subfamily has density **7/192**, leaving density **7/576** of clocks that do pack, but cannot be packed by the literal cube-root construction. On the slice p≡7 mod 8 the corresponding absolute densities among all primes are 1/24, 1/32 and 1/96.

The input is the [exact cubic character criterion](https://github.com/eliottcassidy2000/math/blob/e0bdd092b288bb669e898ed9754cdc1d9aad490e/research/cubic_character_exact_schur_stratum_criterion.md), also independently established [with a finite-modulus replay](https://github.com/eliottcassidy2000/math/commit/7495657d60df768162344eba9afed57157344ebf). This extends the [literal-packet slice calculation](https://github.com/eliottcassidy2000/math/commit/3da4ea61f3bbbca02a4cd97811fa1b1b9fa2d7b7); it is not a count of sharp packings that leave or move leftover orbits. The archive's [delayed elliptic clock density](https://github.com/eliottcassidy2000/math/commit/7fc32a8220b363c2c59b45bc1a5f9f63efad712f) gives the reusable move: control exact valuation layers by finite Frobenius conditions before letting the depth grow.

Write h=ord_p(2), b=v3(p−1), r=v3((p−1)/h). For k≥1, the condition r≥k is complete splitting in K_k=Q(ζ_(3^k),2^(1/3^k)), away from 2 and 3. In fact splitting requires the roots of unity and that 2 be a 3^k-th power, exactly the cyclic-group index test. The degree of K_k is 3^k φ(3^k): over the cyclotomic base the radical polynomial is Eisenstein at 2, which is unramified there. In particular the density of r≥1 is 1/6. The literal criterion is b=r≥1 (no factor 3 in h and a primitive cube root exists modulo p).

## Independence comes from the distinct ramification

Every finite layer of the 2-adic order test lies in a Galois 2-extension unramified outside 2, for example Q(ζ_(2^(j+1)),2^(1/2^j)) at j=v2(p−1). At that j, odd h means that 2 is a 2^j-th power; exact j is a cyclotomic Frobenius restriction. The odd-order density is the [classical 7/24 complement to the density of prime divisors of 2^n+1](https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.181/).

For fixed b≥k≥1, the cubic fields needed for r≥k and exact b lie in L=Q(ζ_(3^(b+1)),2^(1/3^k)). Its Galois group has a normal odd-order subgroup, the radical group over the cyclotomic base. Any Galois 2-extension in L must be in the cyclotomic base and is either trivial or Q(√−3): the cyclotomic Galois group is cyclic with 2-part of order two. The quadratic field ramifies at 3 and hence cannot intersect the 2-adic order test fields. The same argument applies to K_k. Thus the relevant finite Frobenius sets have product densities by [Chebotarev](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf); no informal independence of order events is needed.

For exact b≥k the cubic density for r≥k is
```
1/(3^k φ(3^b)) − 1/(3^k φ(3^(b+1))) = 1/3^(b+k).
```
Indeed both terms impose complete splitting in the corresponding cyclotomic-radical compositum. Summing with k=b gives Σ_(b≥1) 1/9^b = 1/8 for b=r≥1. The tails of the dyadic depth and the cubic valuation are contained in p≡1 mod 2^J and p≡1 mod 3^B, respectively, whose prime densities tend to zero. Independence therefore extends to these unions. Multiplying 7/24 by 1/6, 1/8 and their difference gives the stated densities. Replacing the dyadic event by p≡7 mod 8 (density 1/4, with h automatically odd) gives the three slice densities.

# Centered two-weight fold seams: exact local thickening from Teichmüller arithmetic

Combine the [single-prime Witt repair](https://github.com/eliottcassidy2000/math/blob/1897c032d5f606177ddb142c1a427f6aabf2f4a5/research/rule90_single_prime_chamber_ideal_witt_coordinates_20261214.md) with [Euler's two-weight exchange/collision calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/6a5fc8a2f1020d1c4b30b3576a99ea37b29cedc2/cards/marked-ray-escape/fold-overlap-two-weight-collision.md). Here we **first** repair at one prime p, **then** restrict to an explicitly centered slice and reduce modulo p. Do not impose the center first and run δ on the smaller ring: substitution of the integer weights need not respect coordinate-power Frobenius.

Take r copies of x and s copies of y, versus r copies of z and s copies of w, with positive weights r,s. On the zero-weighted-center slice put
```
(x,y)=(s u,−r u),    (z,w)=(s v,−r v).
```
After reducing modulo p, set
```
A = r[ s mod p ] + s[ −r mod p ]  in W(F_p)=Z_p,
a = v_p(A), with a=∞ if A=0.
```
Then the restricted special-fiber repaired ideal is exactly **((u−v)^(p^a))** if a<∞, and the zero ideal if a=∞. In particular this thickening is governed by a scalar in the p-adic integers, not just by whether the two weights agree mod p.

## Calculation

The pre-restriction repair has Witt-coordinate generators for r[x]+s[y]−r[z]−s[w]. Witt functoriality and multiplicativity of Teichmüller representatives make its image exactly the vector A([u]−[v]) over F_p[u,v]. Unit multiplication by A/p^a is triangular and preserves generated coordinate ideals in every truncation, with inverse unit multiplication. Multiplication by p^a in characteristic p shifts by a places and raises coordinates to p^a. The coordinates of [u]−[v] generate (u−v): the first is u−v and every coordinate vanishes on the diagonal. This proves the formula including A=0. The argument describes the ideal of the **restricted** special fiber; it does not assert anything about flatness of the total overlap.

For coprime r,s the exponent is explicit:
- At odd p not dividing rs, a=v_p((s/r)^p−s/r)=v_p(s^(p−1)−r^(p−1)), using a=∞ for equality. Indeed [−r]=−[r] and A is the unit r[r] times ([s/r]−s/r). For a p-adic unit t, factoring t^p−t at its Teichmüller root yields the same valuation as t−[t], because the other factor is −1 mod p.
- At odd p dividing exactly one weight, a is the valuation of that weight: its Teichmüller representative vanishes and the surviving term has the claimed valuation.
- At p=2 with both weights odd, A=r+s. With exactly one even, A is the even weight. These use Teichmüller representatives of 0 and 1, not signed integers from the original marked chart.

## The third Pascal row weights 1 and 3

Here p=2 gives a=2 and the slice ideal ((u−v)^4); p=3 gives ((u−v)^3). At odd p≠3 the exponent is p unless p is base-3 Wieferich, and more generally is p raised to v_p(3^(p−1)−1). For p=11, 3^10−1=121·488, so the ideal is **((u−v)^121)**. This is a stronger thickening at an odd local test, rather than a genuine exchange of the locations. These computations retain the literal marked weights.

For comparison, over Q on the same slice and for unequal weights r,s, the single-prime repair is (u^p−v^p): the first nonzero ghost is a nonzero rational multiple of u^p−v^p, higher ghosts are multiples, and rational triangular Witt recursion preserves that ideal. Over Q with all primes acting, the third-row pair instead requires both the square and cubic differences. Thus rational equality, a one-place repair, and the special-fiber thickening are three different comparisons. Nothing here settles simultaneous dependent gluing, the longest divisibility run in actual prime differences, or Gilbreath.

# A minimal typed anchor bank repairs both the 2- and 7-adic cycle modes

Conditional on the 90-site Moore-57 equality case. Start with the [stack of unrestricted outside walk Grams](https://github.com/eliottcassidy2000/math/blob/bc7700825eebf91548854dc1df7cbf89497e79bb/research/moore57-support90-walk-grams-exact-28-index.md). It leaves centered cycle modes at 2 and 7 and one global bit at 2. A typed **anchor mark** below means one row of the Gram formed using only the five-packets of that anchor's sign. It is an aggregate over those packets, not a row of an untyped walk Gram and not a read of an arbitrary five-packet itself.

The same named bank of anchor marks can repair the centered modes at both primes, using exactly the number needed at 2. One extra direct five-packet sum of either sign removes the global dyadic bit. These read counts are optimal among scalar linear reads at the prime in question; the construction uses the stated typed reads and achieves the lower bound at both primes if the 7-adic menu is restricted to its indicated subset.

## Explicit common bank

Number the positions on each support cycle cyclically from 0. Write l for its length.

* At 2, keep the first 1 position if l is odd or the first 2 if l is even. If 3 divides l add two more consecutive positions on that cycle. On each shore omit the last chosen mark from any one odd cycle.
* At 7, keep the first 2 positions for each divisibility among 3 and 4 that l satisfies (so the first 4 if both). All those positions are in the 2-adic menu, including on an odd cycle where the last 2-adic mark was omitted.

There is an odd cycle on each shore because its length sum is 45. If (d_2) counts the 2-adic centered marks, then
```
d2 = (# odd cycles) + 2·(# even cycles) + 2·(# lengths divisible by 3) − 2.
d7 = 2·(# lengths divisible by 3) + 2·(# lengths divisible by 4).
```
All counts include both shores. At 2 the total is (d_2+1) after the extra direct packet sum; at 7 it is (d_7).

## Why these exact positions work

On either centered sign bank the joint Gram minus the separate five-packet Gram is (45I). Thus on a centered blind vector an added typed Gram row is just its named coordinate times (-45), a unit at both primes. At 2 the surviving global constant is the vector that is one on both shores. The separate five-packet Gram has row sum 50, so all its rows vanish on that constant. A direct five-packet sum evaluates to 5 on it and removes it once the centered modes are known. At 7 the extra total-sum row of the walk stack has already removed the global mode.

The two factors of the joint Laurent polynomial are (S^2-7S+1) and (S^2+8S+1). At 2 they give a period-three zero-sum mode when (3|l), and an independent period-two mode (constant on an odd cycle). On an odd 3-divisible cycle their sum is any period-three word. On an even 3-divisible cycle the combined form, on the first four positions, is
```
(a+c, b+d, a+c+d, b+c).
```
It is invertible in the four parameters. The shorter listed prefixes work immediately in the other cases. When the last mark is omitted on an odd cycle, its missing coordinate (or missing residue class in the period-three case) appears an odd number of times in the shore's sum. The known zero centered sum therefore recovers the withheld value.

At 7 the first factor gives a period-four mode ((c,d,-c,-d)), the second a period-three mode ((a,b,-a-b)). If both exist, their first four values are
```
(a+c, b+d, -a-b-c, a-d).
```
The first plus the third determines (-b), then the second determines (d), the fourth gives (a), and the first gives (c). Either mode alone is read from its first two values. All these modes already have sum zero on their cycles.

The counts are the dimensions of the remaining kernels modulo the respective primes, so fewer scalar linear reads cannot repair them. Full rank after stacking modulo a prime means a unit minor exists over the corresponding integer ring. Consequently the same selected typed rows remove every positive Smith slot at that prime, not merely the first digit. This repairs prescribed arithmetic reads; it does not reconstruct the signs or addresses from untyped data alone or decide the graph's existence.

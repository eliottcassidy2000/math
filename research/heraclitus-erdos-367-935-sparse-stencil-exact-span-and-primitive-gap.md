# Erdős #367/#935: exact sparse stencil span and primitive gaps

The earlier [symmetric moment and CRT archive](../05-knowledge/results/shared_crt_gram_occupancy_lattice_padding_erdos_20261212.md) provides ideal moment pairs. The new checks below certify the **least joint span** and uniqueness for the sparse height-optimal stencils, and give the exact primitive gaps of the best order-six stencil.

Let A(n)=∏(n+a_i) and B(n)=∏(n+b_i), where the offset multisets are nonnegative integer multisets translated jointly to start at 0. Order t means that power sums through t−1 match, including degree zero, and that the sides are genuinely distinct. A weight of at least t per side is necessary: with weight m<t, Newton identities recover the whole monic polynomial from the first m power sums. At weight t the same identities make B−A a nonzero constant.

| Order (= side weight) | Repeats allowed? | Least joint span | Unique pair, up to switching sides and translation | Absolute gap |
|---|---|---:|---|---:|
| 4 | yes | 7 | {0,3,4,7} / {1,1,6,6} | 36 |
| 4 | no | 11 | {0,4,7,11} / {1,2,9,10} | 180 |
| 5 | either | 18 | {0,4,8,16,17} / {1,2,10,14,18} | 5040 |
| 6 | yes | 16 | {0,3,5,11,13,16} / {1,1,8,8,15,15} | 14400 |
| 6 | no | 22 | {0,5,6,16,17,22} / {1,2,10,12,20,21} | 100800 |

Thus permitting repeated factors gives **one extra order in a shorter interval** than the light order-five witness. The cheapest span-six-order stencil has only nine distinct factor sites; requiring all factors on each side to be distinct increases its span by six. The plateaus here concern the minimum *side weight* only: no claim about minimizing span when heavier stencils are permitted. The archive already has the moment identities in lower rows of this weight scale; the comparison and uniqueness are exact enumeration.

## Clean order-six abc inputs on three eighths of the starts

For the width-16 pair put B=[(n+1)(n+8)(n+15)]² and A=B−14400 (for positive n). The ordinary gcd g=(A,B)=(B,14400), and 14400=2⁶·3²·5². Exactly one factor inside the square is divisible by 3. A factor is divisible by 5 just when n≡0,2,4 mod 5. The 2-adic exponent of g is 2 for n≡2,6 mod 8, 4 for n≡4 mod 8, and 6 otherwise. For odd n, the two even factors differ by 14, so their combined valuation is at least 3. For even n, only n+8 is even. CRT now gives:

| Primitive gap 14400/g | Density (exact frequency mod 40) |
|---:|---:|
| 1 | 15/40 |
| 4 | 3/40 |
| 16 | 6/40 |
| 25 | 10/40 |
| 100 | 2/40 |
| 400 | 4/40 |

All normalized triples are coprime. The primitive gap is always at most 400 and is 1 on exactly 3/8 of starts, not merely on a chosen subprogression. Because the normalized height is ≍n⁶ and its radical divides 30 times the radical of the nine factor sites, abc, if assumed, would force that nine-site radical to be ≫ε n^(6/(1+ε)). This does not prove the conjectured all-start bounds. The cited [Foundation-0 proof directory](https://github.com/Foundation-0/math0/tree/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures) supplies conditional upper-bound reductions; this note does not use or certify their upstream abc premise.

## Exact enumeration, reproducible without dependencies

This is exhaustive: sorted tuple representatives include every multiset, and every new maximum is visited, so a collision exists exactly when the corresponding joint span has been reached. A first collision cannot have positive common minimum since shifting would produce an earlier collision while preserving all equal lower moments. The counts at the stopping layer are respectively 330, 495, 33,649 (11,628 strict), 74,613, 100,947. All sums below are exact in Python. Each test has exactly one unordered pair at its first layer.

```python
from itertools import combinations, combinations_with_replacement
from math import prod, gcd
from collections import Counter

def first(m, strict, limit):
    combos = combinations if strict else combinations_with_replacement
    seen = {}
    count = 0
    for d in range(limit + 1):
        pairs = []
        for a in combos(range(d if strict else d+1), m-1):
            a = a + (d,)
            key = tuple(sum(x**i for x in a) for i in range(1, m))
            pairs.extend((b,a) for b in seen.get(key, ()))
            seen.setdefault(key, []).append(a)
            count += 1
        if pairs:
            assert len(pairs) == 1
            return d, count, pairs[0], abs(prod(pairs[0][0])-prod(pairs[0][1]))
assert [first(m,s,d)[:2] for m,s,d in [(4,False,7),(4,True,11),
    (5,False,18),(5,True,18),(6,False,16),(6,True,22)]] == [
    (7,330),(11,495),(18,33649),(18,11628),(16,74613),(22,100947)]
assert Counter(14400//gcd(((n+1)*(n+8)*(n+15))**2,14400)
               for n in range(40)) == {1:15,4:3,16:6,25:10,100:2,400:4}
```

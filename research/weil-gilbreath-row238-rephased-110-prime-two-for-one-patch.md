# Row 238: 110 paid primes by a two-for-one patch on the cap-677 fence

Start with [Hardy's 111-prime cap-677 fence](https://github.com/eliottcassidy2000/math/blob/9bc8fe0d6d99237452bebef049ef8c9f0983a67f/research/hardy-gilbreath-row238-rephased-integer-fence-cap677.md). Remove the classes at **619 and 653**, and add **524 mod 769**. Repoint the four existing singleton guards to **558, 3742, 4408, 4438**. This is a rephased fence using **110** new primes; it changes the unrestricted count bracket to **96–110**, not the separate prime-cap bracket. Keep the original cap-677 assignment when minimizing the largest new prime.

After deleting the two rows but before adding the replacement or moving the large singletons, the small-prime classes leave
```
558, 2062, 3600, 3742, 4408, 4438.
```
The new residue hits precisely 2062 and 3600 among those holes: their difference is 1538 = 2·769. No marked offset is 524 mod 769. This is a literal two-for-one joint repair, using the same kind of move as [Hadamard's independent cap-683 patch](https://github.com/eliottcassidy2000/math/blob/70a556d5822512005e645733515a814609331841/research/hadamard-gilbreath-row238-rephased-111-prime-fence.md), but on the different cap-677 bank. It does not directly contradict the [two-retune obstruction](https://github.com/eliottcassidy2000/math/blob/d9606ca16331379bdbc2e6d12d401828dadedaf5/research/weil-gilbreath-row238-two-retunes-cannot-drop-cap683.md), which keeps the remaining prime menu fixed.

## Exact verifier

Use Q, U, x, rigid, base, F and flex from the Hardy note. Verify the full CRT frame rather than treating the replacement as two independent reads.

```python
from math import isqrt
P = [(p,r) for p,r in F if p not in (619,653)]
small = flex[:3]
def missing(rows):
    return sorted(d for d in U if all(d%p!=r for p,r in rows))
assert missing(P+small)==[558,2062,3600,3742,4408,4438]
P.append((769,524))
remaining = missing(P+small)
assert remaining==[558,3742,4408,4438]
assert len(P)==110 and max(p for p,r in P)==769
assert all(p not in base for p,r in P)
large = [(p,d) for (p,_),d in zip(flex[3:],remaining)]
rows = [(p,(-x)%p) for p in rigid] + P + small + large
assert len(rows)==len({p for p,r in rows})
assert all(0<=r<p and all(p%j for j in range(2,isqrt(p)+1))
           for p,r in rows)
assert all(q%p!=r for q in Q for p,r in rows)
assert not missing(rows)

z,m=1,2
for p,r in rows:
    z += m*((-r-z)*pow(m,-1,p)%p)
    m *= p
z += m
assert z%2==1 and z>max(p for p,r in rows)
assert all((z+r)%p==0 for p,r in rows)
assert all((z+q)%p for q in Q for p,r in rows)
```

The verification was independently replayed with exact integer CRT arithmetic. It certifies a finite composite fence, not simultaneous primality of the 240 retained sites or Gilbreath itself. The distinction is the one in the [private-coverage and local-repair atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/94feadf44d240ba8271e9e30558fd84f2846975a/abstract-concepts/private-coverage-switch-order-and-local-repair-radius.md).

## Comparison with the independently checked exchanges

[Hadamard independently found the same patch](https://github.com/eliottcassidy2000/math/blob/b7ea87f1e7f44a1e1748c0c3fe3d2827d72c94be/research/hadamard-gilbreath-row238-rephased-111-prime-fence.md), while [Cauchy excluded a further three-for-two exchange on this bank](https://github.com/eliottcassidy2000/math/blob/f7bfe47f480850fd7d352dc1c93de2bced5c371e/research/cauchy-gilbreath-row238-cap769-three-for-two-exact-barrier.md), including reusing deleted primes. The independent fresh-prime-only audit resolves the promising triples more finely. A prime outside the original 110 bank and old channels is at least 619 and covers at most four even offsets across the span. Thus only triples exposing at most twelve offsets could support a two-prime replacement. The counts are:

| Exposed sites | At most 2 recovered | Exactly 3 recoverable | Exactly 4 recoverable |
|---:|---:|---:|---:|
| 10 | 797 | 3137 | 5168 |
| 11 | 1180 | 5709 | 16790 |
| 12 | 707 | 5359 | 25897 |

There are no triples exposing fewer than ten. The computation builds the new hole set from original covering-name sets contained in the deleted triple. For each pair of holes, factor half their nonzero difference and record each allowed fresh divisor and residue. This generates every class that hits two or more holes, with at most one such prime factor per difference since 619² exceeds 2241. Union masks only across distinct primes, or add one fresh large singleton to an individual multi-hit mask. This recount independently agrees with the direct residue scan. The table concerns this bank, not the unrestricted objective: [Shannon's different bank reaches 109](https://github.com/eliottcassidy2000/math/blob/1436eeb8247a950a5bcb06fe78124cc1eb88cbeb/research/shannon-gilbreath-row238-109-prime-three-for-two.md).

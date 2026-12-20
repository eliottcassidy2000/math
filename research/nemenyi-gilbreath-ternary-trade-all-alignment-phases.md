# Every alignment phase of the sharp ternary trade occurs on consecutive primes

The [sharp span-70 two-slot ternary trade](https://github.com/eliottcassidy2000/math/blob/7f423994507da80383f6a6fc885c19cb5c0ee841/research/nemenyi-gilbreath-ternary-two-slot-trade-sharp-span70.md) attains an unchanged integer depth-eight apex with two marked carries visiting all three values and all other carries fixed. The original certificates covered starts 4 and 7 modulo 9. The missing phase 1 also occurs with all three gap words, without widening the interval. Thus the minimum is 70 separately in **every possible phase** of the sharp template.

| Physical offsets | Start 1 mod 9 (new) | Start 4 mod 9 | Start 7 mod 9 |
|---|---:|---:|---:|
| 0,4,6,10,22,24,36,42,66,70 | 209508489937 | 72761927737 | 7598159557 |
| 0,4,6,10,22,24,36,60,66,70 | 95828814667 | 19927931917 | 18558068587 |
| 0,4,6,10,22,42,54,60,66,70 | 17873005897 | 48512118037 | 99912757327 |

Within each column these are consecutive prime words with identical labeled residues even modulo 18. At the slots (1,4),(4,1), the first carry pairs are respectively (2,0),(0,1),(1,2), with other seven entries zero. All nine exact apices are zero. Trial division of every site in the nine closed intervals verifies consecutivity; the search wheel is not part of the primality certificate.

## Two different reasons the phase table is complete

The offsets use exactly residues 0 and 1 modulo 3, so for starts greater than 3 any admissible translation must begin at 1 modulo 3. This leaves exactly the three phases displayed. The old sharp-span argument gives uniqueness of the unordered gap-shape triple and excludes shorter spans even without fixing a phase. Hence the table does not require rerunning the shape enumeration.

There is also a separate limit on **precision**: the differences of corresponding relative offsets across the triple have gcd 18 (one difference is 18 and all are multiples of 18). Since the first offset is zero, a matching labeled absolute word modulo m first requires that its starts agree modulo m. It then requires all relative differences to vanish modulo m. Therefore the full trade at span 70 can align modulo m exactly when m divides 18. The exhibited columns realize all such moduli. In particular there is no lift of the full trade to mod 27 at this span, despite filling every mod-9 phase. This is the distinction between a phase roster and improving the precision of its observation, in the [staircase address/survival dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md).

These are interior consecutive-prime windows, not a claim about the anchored prime-2 boundary.

## Exact replay (Python 3)

```python
from math import comb, isqrt

rows = [
    ([0,4,6,10,22,24,36,42,66,70], [209508489937,72761927737,7598159557]),
    ([0,4,6,10,22,24,36,60,66,70], [95828814667,19927931917,18558068587]),
    ([0,4,6,10,22,42,54,60,66,70], [17873005897,48512118037,99912757327]),
]
def prime(n):
    return n == 2 or (n > 2 and n%2 == 1 and
        all(n%d for d in range(3,isqrt(n)+1,2)))

for j in range(3):
    words = []
    for offsets, starts in rows:
        s = starts[j]
        assert s > 11 and s%9 == [1,4,7][j]
        assert [x for x in range(71) if prime(s+x)] == offsets
        words.append(tuple((s+x)%18 for x in offsets))
    assert len(set(words)) == 1

for (offsets,_), pair in zip(rows, [(2,0),(0,1),(1,2)]):
    g = [(b-a)//2 for a,b in zip(offsets,offsets[1:])]
    L = sum((-1)**(8-i)*comb(8,i)*x for i,x in enumerate(g))
    a, S0, S1, marks = g, 0, 0, {}
    for t in range(8):
        m = 7-t
        for i,(x,y) in enumerate(zip(a,a[1:])):
            w = (-1)**(m-i)*comb(m,i)
            f = max(0,x-y)
            if w%3:
                S0 += w*f
            else:
                assert w%9 != 0
                S1 += w//3*f
                marks[t,i] = f%3
        a = [abs(y-x) for x,y in zip(a,a[1:])]
    assert a == [0] and L+2*S0+6*S1 == 0 and (L%9,S0%9) == (5,8)
    assert len(marks) == 9
    assert (marks.pop((1,4)),marks.pop((4,1))) == pair
    assert all(v == 0 for v in marks.values())
```

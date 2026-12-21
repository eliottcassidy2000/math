# Terminal Chan–Pak modules: the exact low-ratio alphabet

The returning terminal operation of [Euler](https://github.com/eliottcassidy2000/math/blob/ca5d1530acf637136569b0cc632c751b11edbc4a/research/chan-pak-terminal-root-returns-two-register-product.md) acts diagonally by (h,f), where h is the Hamilton-path count and f counts ordered two-path covers allowing empty slots. Starting from [Riemann's bounded-ratio lemma](https://github.com/eliottcassidy2000/math/blob/7392a04a4f95eb6ae75c50fc33a6c9c4e9bcdd7f/research/riemann-chan-pak-gap-module-ratio-finite-height.md), the complete positive-module alphabet with f/h <= 8 is

| n | (h,f) | labelled boards |
|---|---|---|
| 1 | (1,2) | 1 |
| 2 | (1,4) | 2 |
| 3 | (3,12), (1,8) | 2, 6 |
| 4 | (5,32), (3,24) | 24, 16 |
| 5 | (15,108), (13,104), (15,120) | 40, 120, 24 |
| 6 | none | 0 |

Thus the exact ratio spectrum through 8 is {2,4,32/5,36/5,8}. The (32/5,36/5) interval is empty; in particular this permits no exact 7-to-1 *register gain ratio*, even allowing any number of literal terminal returns. In fact a product of at least two factors through 8 can only be 4 or 8. This is not an obstruction to a pair of actual Hamilton totals p and 7p constructed with a different transfer or differing initial states.

## An all-order cycle identity

Let c count directed Hamilton cycles up to rotation, and d count unordered two-path covers with both paths nonempty such that neither concatenation is a Hamilton path. Then

    f = 2*n*h - n*(n-1)*c + 2*d.

The 2h empty-sided covers are separate. Partition the others into unordered pairs by swapping slots. For each of the (n-1) internal cuts of any Hamilton path, the reversed slot order is joinable exactly when the path's last vertex beats its first. The paths with that property are the n rotations of each directed Hamilton cycle. Hence the nonempty swaps with two joinable orders number n*(n-1)*c/2. The total number of joinable orders is (n-1)*h. Counting the swaps with zero, one and two joinable orders proves the identity (for n=1, use c=d=0). In particular a search with f/h <= R must have n*(n-1)*c >= (2*n-R)*h. This is a second exact rejection test for modules with a independently known cycle count.

## Reproduction (Python 3)

No large-order assumption is made. Riemann's bound f/h >= n+1 with equality only for n=1 and the directed 3-cycle eliminates n>=7. Exhaust the rest:

```python
from collections import Counter
from itertools import combinations

for n in range(1,7):
    pairs = list(combinations(range(n),2))
    full = (1<<n)-1
    ok = Counter()
    from fractions import Fraction
    best = None
    for mask in range(1<<len(pairs)):
        out = [0]*n
        for k,(i,j) in enumerate(pairs):
            u,v = (i,j) if mask>>k&1 else (j,i)
            out[u] |= 1<<v
        d = [[0]*n for _ in range(full+1)]
        h = [1]+[0]*full
        for s in range(1,full+1):
            for v in range(n):
                if s>>v&1:
                    t = s^(1<<v)
                    d[s][v] = (sum(d[t][u] for u in range(n)
                                   if out[u]>>v&1) if t else 1)
            h[s] = sum(d[s])
        f = sum(h[s]*h[full^s] for s in range(full+1))
        if f <= 8*h[full]:
            ok[h[full],f] += 1
        ratio = Fraction(f,h[full])
        best = ratio if best is None else min(ratio,best)
    print(n, sorted(ok.items()), best)
```

The minimum ratios for orders 1 through 6 are 2, 4, 4, 32/5, 36/5 and 352/37 respectively. Counts in the table are of labeled orientations, not isomorphism classes.

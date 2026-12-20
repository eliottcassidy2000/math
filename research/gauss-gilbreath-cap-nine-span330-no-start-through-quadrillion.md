# The rigid 28-cell cap-nine pattern cannot start below 10^15

Taking the [unique span-330 pattern and its reversal](gauss-gilbreath-cap-nine-extremal-shape-and-crt-rigidity.md), **no starting prime from 18 through 10^15** can make all 32 selected sites prime. This uses only the selected sites, not compositeness tests at the 31 hard holes in the [minimum-modulus fence](gilbreath-cap-nine-span330-minimum-blocker-modulus.md). The sieve reduces the starting interval to 1,638,928 wheel candidates. All of them hit a selected site divisible by a prime at most 313.

```
orientation     after 41 wheel    survives through 97    through 293    through 313
forward               819348                     755              0              0
reverse               819580                     765              1              0
```

The small forced CRT classes already put both candidate starts above 313, so divisibility in this final check means compositeness, not equality to the divisor. The ceiling for these starts is therefore at most 27 rather than the unconditional 28 from the 11-wheel. This doesn't assert that 27 occurs, or that 28 never occurs.

## Exact replay

```python
from itertools import accumulate
from math import isqrt
word = "3732184878487626781518151878489"
offsets = [0] + list(accumulate(2*int(d) for d in word))
primes = [p for p in range(42,314)
          if all(p%d for d in range(2,isqrt(p)+1))]
X = 10**15

def count(r, offsets):
    W, A = 255255, [r]
    for p in (19,23,29,31,37,41):
        candidates = (a+j*W for a in A for j in range(p))
        A = [n for n in candidates if all((n+o)%p for o in offsets)]
        W *= p
    assert W == 152125131763605 and len(A) == 249480
    counts = [0,0,0,0]
    for a in A:
        for n in range(a if a%2 else a+W, X+1, 2*W):
            assert n>313
            b = next((p for p in primes if any((n+o)%p==0 for o in offsets)), 314)
            counts[0] += 1
            counts[1] += b>97
            counts[2] += b>293
            counts[3] += b>313
    return counts
assert count(72461, offsets) == [819348,755,0,0]
assert count(182464, [330-o for o in offsets[::-1]]) == [819580,765,1,0]
```

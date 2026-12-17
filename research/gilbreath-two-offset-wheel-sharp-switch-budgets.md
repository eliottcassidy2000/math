# Switch-sensitive drift caps on a two-offset Gilbreath wall

The [finite accumulated-drift palette bound](https://github.com/eliottcassidy2000/math/blob/9878f0ac45f55f514328e21c72c58979c74d96bf/research/littlewood-gilbreath-finite-drift-palette-prime-wall.md) allows the physical block boundary primes to move freely between rails a+jS and a+jS+2. The wheel projection forgets how many times the accumulated error changed. Keeping that mark gives an exact stronger conditional cap.

Assume gcd(S,15)=1, the marked primes exceed 5, and the accumulated drift is in {0,2}. At each j use r=a+jS mod 15 and list which of r,r+2 are units mod 15. A dead position terminates the run. Otherwise keep the forced choices and erase the positions where both are allowed. The fewest changes of rail is exactly the number of alternations in this forced subsequence: any change between two forced choices is required, and all erased positions between two consecutive forced choices can be filled with the earlier choice. This minimum attaches to each finite interval, not to just its endpoints.

The following exact maxima count marked boundaries, not ordinary gaps. Opposite strides agree by reversing the intervals.

| S mod 15 up to sign | K=0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | unrestricted |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 4 | 5 | 7 | 7 | 7 | 7 | 7 | 7 |
| 2 | 2 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 10 |
| 4 | 2 | 4 | 5 | 6 | 8 | 10 | 11 | 12 | 12 |
| 7 | 2 | 4 | 5 | 7 | 8 | 9 | 11 | 13 | 13 |

Thus any six marked boundaries force at least three actual rail changes, and thirteen force at least seven, even allowing adversarial order. A constant rail permits at most two: mod 3 alone forces this. The minima and maxima are exact for the 3/5 wheel, not claims of realizable consecutive-prime sequences. A derived restriction on successive block gaps would therefore suffice to invoke stricter caps, but no such general restriction is assumed or proved. For example, if at most two physical block-stride deviations are nonzero, and each nonzero deviation marks one change of rail, the cap is five irrespective of the four stride classes. This follows since the physical stride is S+e_(j+1)−e_j.

Exact finite replay:

```python
from math import gcd
for S in [1,2,4,7]:
    best = [0]*8
    for a in range(15):
        prev, changes = None, 0
        for j in range(15):  # includes a dead residue since S is a unit
            ok = [e for e in (0,2) if gcd(a+j*S+e,15) == 1]
            if not ok:
                break
            if len(ok) == 1:
                changes += int(prev is not None and prev != ok[0])
                prev = ok[0]
            for K in range(changes,8):
                best[K] = max(best[K],j+1)
    print(S,best)
```

For a larger palette the same retained quantity is a shortest-path problem on the lists of lawful offsets; switch cost is zero on an unchanged offset and one otherwise. The binary forced-choice simplification cannot just be repeated on three colors: the successive lists {0,1}, {1,2}, {0,2} contain no forced position but require one switch. This is the same distinction between a direct observable and a marked lift that appears in the [two-axis rounding and aspect-frontier comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/dc8be6705e673bdafd58d15e09d55e66f691c03d/abstract-concepts/mondrian-minimum-gap-permanent-frontier.md). Here the deleted mark is the ordered list of selected offsets. No inference about arbitrary accumulated drift, the Cramér-scale gap conjecture, or the infinite Gilbreath wall follows.

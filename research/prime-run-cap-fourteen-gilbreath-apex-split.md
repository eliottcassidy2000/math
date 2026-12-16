# Gap cap 14: the 253-site ceiling does not fix the Gilbreath apex

Use the 66 normalized admissible extremizers from [the cap-14 certificate](https://github.com/eliottcassidy2000/math/blob/07e060470dcbb351308db82dcadd9b66d56e64ba/research/prime-run-gap-fourteen-admissible-ceiling-253.md). This is the counterpart of [Parmenides's gap-10 half-gap calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/a24b0b6d1ba4315baca8f6b4ec836b56e06e4ede/concepts/guarded-computation/gilbreath-gap-ten-near-extremal-deletion-versus-end-extension.md), where all six extremal apices are 1.

At cap 14, 12 half-gap rows first become binary at depth 12; the other 54 first become binary at depth 15. Their terminal values are **30 zeros and 36 ones**, and both values occur at each diameter. All 132 endpoint trims (252 sites) are distinct modulo translation. Depending on the extremizer, there are 138–141 legal single interior deletions, where legal means that the two merged gaps sum to at most 14. Those deletes preserve admissibility but are not subruns of that parent.

| Diameter | First binary depth | Terminal value | Count |
|---:|---:|---:|---:|
| 1790 | 12 | 1 | 2 |
| 1790 | 15 | 0 | 2 |
| 1790 | 15 | 1 | 10 |
| 1800 | 12 | 0 | 6 |
| 1800 | 12 | 1 | 4 |
| 1800 | 15 | 0 | 22 |
| 1800 | 15 | 1 | 20 |

Independent parity check: the number of gap inputs that reach the terminal bit by Rule 90 is 2^popcount(251)=128. If the offsets are t_i for i=0,…,252, then the apex modulo 2 is the XOR of t_i/2 mod 2 at submask indices i of 252: writing the half-gaps as consecutive differences of t_i/2 adds one factor (1+x) to the Pascal filter (1+x)^251. There are 64 marked offsets. Because every terminal value here is binary, this gives the exact apex once binary entry has been verified. It does not determine the depth of binary entry. These are interior triangles of admissible templates; even conditional prime realization would not anchor any template at 2.

Replay after obtaining the normalized set winners from the cap-14 code:

```python
from collections import Counter
C=Counter()
for w in winners:
    a=[(v-u)//2 for u,v in zip(w,w[1:])]
    d=0
    first=None
    while True:
        if max(a)<=1 and first is None: first=d
        if len(a)==1: break
        a=[abs(x-y) for x,y in zip(a,a[1:])]
        d+=1
    assert a[0] == sum(w[i]//2 for i in range(253) if (i & 252)==i)%2
    C[w[-1],first,a[0]]+=1
print(C)
```

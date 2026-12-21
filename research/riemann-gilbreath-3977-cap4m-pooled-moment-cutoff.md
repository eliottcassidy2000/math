# Thirteen eight-gap blocks hide pooled moments through five at cap 4M

Take the isolated normalized apex 3977 experiment on the 159,999,997 anchor, with the thirteen aligned eight-gap blocks in the forced parity inverse. Assume the tapes coincide off those blocks, have the same site residues modulo M=1155, and have cap 4M. Assume moments of degrees 0 through 3 agree separately on each block. Then the sharp additional pooled threshold is degree six: all pooled moments through five can agree, but degrees 4, 5 and 6 cannot all agree. This is a parity-tape result under this isolated support assumption, not a test on actual consecutive prime gaps or a new integer cooling certificate.

Any normalized difference belongs to {−3,−1,1,3}. The four profiles surviving the local moments, numbered from zero, are
(−1,1,3,−3,−3,3,1,−1), (−1,3,−3,1,1,−3,3,−1), and the negatives in reverse order. For any prescribed residue, choose the lower representative in [1,M] and the upper by the required odd multiple of M; orient them to realize the sign. This works for arbitrary common site residues, and it reproduces the same parity flips as the inverse stencil. The moment test uses positions 8j+i, 0≤j<13 and 0≤i<8; translating the position origin does not change simultaneous equality of all tested orders.

A pooled agreement through degree five is realized by the profile indices (3,1,1,1,0,0,3,3,3,3,2,0,0). For exact exclusion at degree six, split the thirteen blocks into six and seven and match opposite vectors of moments (4,5,6). The reproducible integer check is:

```python
from itertools import product
A = [(-1,1,3,-3,-3,3,1,-1), (-1,3,-3,1,1,-3,3,-1)]
A += [tuple(-x for x in w) for w in A[::-1]]
assert set(A) == {w for w in product((-3,-1,1,3),repeat=8)
                 if all(sum(x*i**k for i,x in enumerate(w))==0
                        for k in range(4))}
B = [[tuple(sum(x*(8*j+i)**k for i,x in enumerate(w))
            for k in (4,5,6)) for w in A] for j in range(13)]
def mom(off, seq):
    return tuple(sum(B[off+j][t][k] for j,t in enumerate(seq))
                 for k in range(3))
w = (3,1,1,1,0,0,3,3,3,3,2,0,0)
assert mom(0,w)[:2] == (0,0)
left = {mom(0,w) for w in product(range(4),repeat=6)}
assert all(tuple(-x for x in mom(6,w)) not in left
           for w in product(range(4),repeat=7))
```

This complements the [pooled cubic at cap 3M](https://github.com/eliottcassidy2000/abstract-structures/blob/75f31a42f6ebdc0640f8b1d0f4317db2caad674f/abstract-concepts/tower-singer-single-read-and-gilbreath-third-moment-cap.md) and the [per-block cutoff at a larger cap](https://github.com/eliottcassidy2000/math/blob/b5d08d2d14852f5b84945d17b400d70c94926638/research/heraclitus-gilbreath-3977-sharp-eight-gap-moment-cutoff.md). Pooling and reading each block separately are different information budgets.
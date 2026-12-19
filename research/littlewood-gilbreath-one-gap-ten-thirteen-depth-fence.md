# One gap ten delays the height-three reset to depth thirteen

Starting from [the cap-eight four-fold binary reset](https://github.com/eliottcassidy2000/math/blob/c9891ccb036e47492f7d8337191ec8f3fbc4fa2c/research/hardy-gilbreath-cap-eight-four-fold-binary-reset.md), allow ordinary gaps ten, but at most one in every fifteen consecutive gaps. All other gaps are at most eight. For any such consecutive-prime window starting above 7, **the fourteenth half-gap difference row and every deeper row have height at most 2**. This is a height-three cutoff, not a binary reset. The proof does not use independence or an asymptotic prime conjecture.

## Reduction to a short wheel

The top row is in [1,5]. The [extremal-cone test](https://github.com/eliottcassidy2000/math/blob/8204e64c2230458b9fe6e8bbd5622baf29a3615e/research/littlewood-gilbreath-extreme-driver-cones-prime-wheel.md) excludes 4 at raw depth at least two: its endpoints 1 and 5 have distinct nonzero residues modulo 3, so an extreme cone would alternate and die by depth two. Thus row two lies in [0,3]. To yield 3 at depth d>=2, its row-two subcone must consist entirely of 0 and 3, and the XOR of its entries at the odd-binomial positions for depth d-2, after division by 3, must be 1. Conversely these conditions suffice.

For d=14 a cone is exactly 15 half-gaps. Enumerate on the 210-wheel, adding one gap at a time. Reject a second 5, any nonunit new prime residue, and any new row-two entry not in {0,3}. All rejections are permanent under appending. At depth 14 there are no surviving words with the required XOR. If there is no 3 in that row, absolute differences never raise the new global bound 2.

```python
from math import gcd

def survivors(W, d):
    hits = []
    def extend(p, start, g, used, bits):
        if len(g) == d+1:
            n = d-2
            v = 0
            for j in range(n+1):
                if j & n == j:
                    v ^= (bits >> j) & 1
            if v:
                hits.append((start, g))
            return
        for b in range(1, 6):
            if b == 5 and used:
                continue
            u = (p + 2*b) % W
            if gcd(u, W) != 1:
                continue
            z = bits
            if len(g) >= 2:
                h = abs(abs(g[-2]-g[-1])-abs(g[-1]-b))
                if h not in (0,3):
                    continue
                z |= (h//3) << (len(g)-2)
            extend(u, start, g+(b,), used or b==5, z)
    for p in range(1,W):
        if gcd(p,W)==1:
            extend(p,p,(),False,0)
    return hits

assert len(survivors(210,13)) == 12
assert survivors(210,14) == []
assert len(survivors(2310,13)) == 2
assert len(survivors(30030,13)) == 4
```

At depth 13 the four 30030 residue/start combinations use a word and its reflection. One word, with allowed start residue 12949, is `(2,3,4,3,2,1,2,3,4,3,2,1,5,1)`. There are fifteen distinct marked prime offsets; only primes <=13 can destroy their admissibility, and all have been checked by the 30030 wheel. **Conditional on Dickson**, this example occurs on consecutive primes infinitely often: for each unmarked odd interior offset choose a different prime larger than the total span and pin the base modulo that prime to make that interloper composite. Such a pin leaves every marked offset nonzero modulo its guarding prime. CRT combines the guards and the admissible wheel start. After substitution, the fifteen linear forms remain admissible at every prime; discard finitely many small starts. This is a conditional sharpness claim, not a witnessed depth-13 prime block.

## Actual prime replay

The ten consecutive primes
`1069543,1069547,1069553,1069561,1069571,1069573,1069577,1069583,1069591,1069597`
give half-gaps `(2,3,4,5,1,2,3,4,3)` and height 3 at depth 8. The second row is (0,0,3,3,0,0,0); at remaining depth six, the exposed positions are 0,2,4,6, so just one of the two 3's contributes. Trial division across the whole interval verifies the consecutive window. An odd sieve through 100,000,000 found respectively 31,986, 8,206, 1,814, 358, 60, 15, and 1 height-three cones at depths 2 through 8 under the one-gap-ten rule, and none later.

The [Rule 180 minimal-seam law](https://github.com/eliottcassidy2000/math/blob/96575b63329ceefe460a49ca91f9494a4b510561/research/weil-rule180-growing-minimal-seam-runs.md) gives the directional comparison: a rare mark's position within the run matters. Here it is handled by an exact wheel and the named Pascal stencil, not by transferring a random-ring law to primes. No conclusion reaches the unbounded actual-prime wall starting at 2.

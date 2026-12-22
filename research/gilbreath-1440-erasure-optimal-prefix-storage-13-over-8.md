# The one-erasure checksum needs exactly 13/8 bits on average

The [ternary erasure checksum](https://github.com/eliottcassidy2000/math/blob/abfc27ec620ffd2015d8c367289240b2b4e3a850/research/gilbreath-1440-ternary-erasure-checksum.md) for the [1440 witness](https://github.com/eliottcassidy2000/math/blob/dd9a12762ec2a4ed8bc322b6787a7698b3f5a73b/research/gilbreath-cap43-phase-menu-1440-certificate.md) also minimizes average binary prefix storage, even against check alphabets with more than three symbols. Under uniform words the exact mean is **13/8 bits**, versus **2** for an XOR-linear checksum. This is the lower-budget counterpart of [Euler's mixed-fault prefix theorem](https://github.com/eliottcassidy2000/math/blob/240c32e73eb790634a321d815fe4c8eaabd493f1/research/gilbreath-1440-budget-three-optimal-prefix-length.md).

Partition the 128 words into 32 four-vertex fibers by fixing all bits except 1 and 5 (zero-indexed). For a fiber with both of those bits clear at u, the three words u, u xor 32, u xor 34 form a triangle in the erasure-confusion graph, while u xor 2 is isolated within the fiber. Thus an independent color class takes at most two words in a fiber, and it can take two only if it uses u xor 2. Those isolated labels have a perfect matching *between* fibers: switch bit 0, so u xor 2 is adjacent to u xor 3. Consequently an independent color class can double at most 16 fibers, and contains at most 32+16=48 words. It is the across-fiber matching, rather than isolated counts inside a fiber, that forces the compression threshold.

Euler's parity-plus-trit formula has class sizes 48,48,32. This vector majorizes every coloring's class sizes, because the first partial sum is at most 48 and the first two at most 96. Given any prefix code, sort its lengths from shortest to longest and attach larger masses to shorter words. Partial summation shows replacing the mass vector by its majorizer cannot increase cost; extra codewords may then be dropped. The optimal prefix lengths for 48,48,32 are 1,2,2 and give (48+96+64)/128=13/8. The XOR-linear image is uniform, so variable length does not help it.

## Checks on the six-phase graph

Construct the undirected graph E by the [ternary replay](https://github.com/eliottcassidy2000/math/blob/abfc27ec620ffd2015d8c367289240b2b4e3a850/research/gilbreath-1440-ternary-erasure-checksum.md); E there is a set of ordered-by-size pairs. The needed tests are:
```python
from itertools import combinations
from collections import Counter
def adj(x,y): return (min(x,y),max(x,y)) in E
for u in range(128):
    if u&34: continue
    A=(u,u^32,u^34)
    assert all(adj(x,y) for x,y in combinations(A,2))
    assert all(not adj(u^2,x) for x in A)
    assert adj(u^2,u^3)
def color(w):
    return ((w&93).bit_count()%2+(1+((w>>1)&1) if w&32 else 0))%3
assert sorted(Counter(color(w) for w in range(128)).values())==[32,48,48]
```
This is one announced erasure with a separately stored checksum, not a result about prime occurrence.

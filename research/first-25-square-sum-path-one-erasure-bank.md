# First-25 square-sum paths: one erased edge read

This continues [Euler's exact noiseless 8-fixed / 4-adaptive result](https://github.com/eliottcassidy2000/math/blob/9239293b27ac942f2a0fc84925d2fba03726814c/research/first-25-square-sum-paths-eight-fixed-four-adaptive-probes.md). One of the ten undirected spanning paths is hidden. A read asks whether a named edge is in it. Physical edges cannot be reread. With one known erasure the optimal widths are **15 fixed, 5 adaptive**. One unknown wrong bit cannot be corrected even adaptively.

## Fixed: forced edges, not a bank search

Eight pairs of paths have full Hamming distance two. The distinguishing edge pairs are
```
2–7 & 7–9         2–14 & 11–14
1–3 & 1–8         3–6 & 6–10
3–13 & 13–23      4–5 & 5–11
4–12 & 12–13      3–13 & 3–22
```
Both edges in every line are required. Their union has 15 edges. Direct pair checking on these 15 gives distance at least two for all 45 unordered pairs, so the bank is unique. Any distance-two pair also supplies common replies against one adversarial error: on the first differing observation reply for one path and on the second for the other. Each has at most one lie, including if an adaptive procedure only queries one of the two.

## Adaptive

Index paths by their endpoint other than 18 in the following order: 2,3,4,8,9,10,11,13,23,22. The numeric mask table and recurrence below reproduce five reads. The information lower bound comes from erasing the first read: at most three further bits in a four-read strategy cannot identify ten paths.

```python
from functools import lru_cache
# Masks in the listed path order, least significant bit first.
queries = [(1,3),(1,8),(1,24),(2,7),(2,14),(3,6),(3,13),
           (3,22),(4,5),(4,12),(5,11),(6,10),(7,9),(11,14),
           (12,13),(12,24),(13,23)]
masks = [733,1015,298,16,1006,32,768,511,81,938,942,991,1007,17,383,725,767]
full = (1<<len(masks))-1
@lru_cache(None)
def ok(S,A,e,d):
    if S.bit_count()<=1: return True
    if d<=0 or S.bit_count()>2**(d-e): return False
    for i,m in enumerate(masks):
        if not ((A>>i)&1): continue
        Y=S&m
        if not Y or Y==S: continue
        B=A^(1<<i)
        if ok(Y,B,e,d-1) and ok(S^Y,B,e,d-1) and (not e or ok(S,B,0,d-1)):
            return True
    return False
assert not ok(1023,full,1,4) and ok(1023,full,1,5)
assert ok(733,full^1,1,4) and ok(1023^733,full^1,1,4) and ok(1023,full^1,0,4)
```
The first edge can be 1–3. The spent erasure bit changes the continuation bank; a robust policy does not simply repeat the noiseless port query.

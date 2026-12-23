# Fano repaired-star quotient is exactly a four-bit parity code

23 Dec 2026. Extends the [eight 3+1-star Fano repair geometry](https://github.com/eliottcassidy2000/math/commit/20d091bb06c08355ccf3e6e0a12a8307930870ed) and [Euler's one-face repair census](https://app.slack.com/archives/C0CR5PHT4LR/p1798027035235859). Rather than recover all 32 selectors, recover only the eight named stars (apex and global color), ignoring which of the three mutable spokes was flipped.

For deletion 013, Q={0,1,3,6}, L={2,4,5}. The four coordinates (06,16,36,24), with the last replaceable by either 25 or45, on all eight roots are exactly
    1001,0110,0101,1010,0011,1100,1111,0000.
They never change under any legal local star flip. This is literally the length-four even parity code: XOR of all four is zero. The three independent bits read the root, the fourth is a redundant error-check bit. Only the twelve cross-board bits are mutable, and recovering those distinguishes all 32 fine states as previously proved.

## Exact robust fixed read hierarchy

For each named star take its four selectors. To distinguish star identity after a fixed set of reads and errors, use only XOR differences between different stars, not within-star flips. There are 217 distinct cross-star differences, of which just 30 are inclusion-minimal, with weight histogram 6:3,8:12,9:3,11:12. For a fixed subset Q of physical edge coordinates, the read distance is min_{cross star x,y} popcount((x XOR y)&Q). A static bank has distance d iff it meets every one of the 30 minimal masks in at least d bits. This is both necessary and sufficient; bigger differences contain a minimal one.

Exhaustive 21-bit mask minimization yields:

|required distance|minimum reads|number of optimal named banks|one mask (lex edge bits)|
|---:|---:|---:|---:|
|1|3|10|5152|
|2|4|3|136224|
|3|8|159|169507|
|4|10|9|1733669|
|5|13|18|1766951|
|6|16|69|1824383|

Thus exact root identification costs 3 reads (10 optimal banks) vs twelve for full state. One arbitrary erased read costs 4; one wrong read costs 8; two wrong reads cost 13. No fixed bank can correct three wrong reads, since full root distance is six. Mixed error/erasure budgets use d>=2e+s+1.

The ten optimal noiseless banks are exactly the three 6-to-basis spokes {06,16,36}, or any two of them plus any one line edge in {24,25,45}. The three optimal distance-two banks are all three spokes plus any one of the line edges. In other words the minimal quotient is the physical four-bit XOR register, with a threefold choice of its last coordinate. All other root information becomes useful only at higher fault budgets.

## Exact replay

```python
from itertools import combinations
from collections import Counter
E=list(combinations(range(7),2)); I={e:i for i,e in enumerate(E)}
roots=[(1356005,0),(865415,1),(422541,3),(408880,6)]
S=[]
for x,a in roots:
    for y in (x,x^((1<<21)-1)):
        S.append([y]+[y^(1<<I[tuple(sorted((a,b)))]) for b in (2,4,5)])
cross={x^y for i,A in enumerate(S) for B in S[:i] for x in A for y in B}
M=[]
for x in sorted(cross,key=lambda x:(x.bit_count(),x)):
    if not any(x&y==y for y in M): M.append(x)
assert len(cross)==217 and Counter(map(int.bit_count,M))=={6:3,8:12,9:3,11:12}
out=[]
for d in range(1,7):
    best=22; ct=0; witness=None
    for x in range(1<<21):
        k=x.bit_count()
        if k>best or k<d:continue
        if all((m&x).bit_count()>=d for m in M):
            if k<best: best=k; ct=0; witness=x
            ct+=1
    out.append((d,best,ct,witness))
assert out==[(1,3,10,5152),(2,4,3,136224),(3,8,159,169507),
             (4,10,9,1733669),(5,13,18,1766951),(6,16,69,1824383)]
```

This is a distinction between three nested objects: the parity root code, the eight 3+1 stars, and the full 32 selectors. The rooted bit register can be kept and protected much more cheaply than the fine selector. In all claims the labels and physical face deletion are fixed; GL(3,2) transports to any non-Fano deletion. No extension to arbitrary Erdős 151 palettes is implied.

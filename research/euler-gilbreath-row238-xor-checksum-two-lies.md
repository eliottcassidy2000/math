# Row 238: a parity checksum for the two-height pin

Continuation of the coarse joint eight-profile calculation (start 10,654,863, zero-based), and the subsequent eight-probe fault-budget note. Write the three named raw choices as a,b,c and the common height bit as f=(1-a)(b XOR c); bank B=(a,a,b,b,c,c,f,f). The two copies of each raw choice come from its two complementary half-gap positions and the two copies of f are distinct sibling cells. Only new cross-position parity checks are counted below. A check is an independent physical read, not an XOR of three possibly corrupted replies.

## Exact checksum upgrade

Append g=a XOR b XOR c. The old opposite-output distance between profiles x,y is 2+2 times their raw Hamming distance. Its minimum is 4; the appended parity separates every raw-distance-one pair and raises the minimum to 5. Pairs at raw distance one exist in every coordinate, so g is the unique affine checksum up to complement that makes the nine-probe bank correct two lies. A pair at distance five forbids correcting two lies and one erasure, or three lies, even with the whole bank. This is an exact improvement, not an assumption of independence of the two pin values.

A single alternate check d=b XOR c instead gives minimum distance 4: the edge in the a-direction is still unprotected. With both g and d the minimum distance remains 5, but d can reduce the number of reads needed at the same fault level (see below). Both checks can be read as parities of the marked local choices, without a read of the heights. Under the earlier zero-based indexing, a is the normalized choice at offset 132 (40 or 42), b at 137 (4 or 6), c at 139 (15 or 17). Thus g is the parity of (q132-40)/2+(q137-4)/2+(q139-15)/2. This needs a genuine comparison channel for that raw expression. It is not fault tolerance if computed solely from the existing noisy reports.

## Exact minimax costs (adaptive/fixed)

| lies, erasures | B | B+d | B+g | B+d+g |
|---|---:|---:|---:|---:|
| 0,2 | 5/5 | 4/4 | 4/4 | 4/4 |
| 0,3 | 6/8 | 6/7 | 6/6 | 5/5 |
| 1,0 | 5/5 | 4/4 | 4/4 | 4/4 |
| 1,1 | 8/8 | 7/7 | 6/6 | 5/5 |
| 1,2 | impossible | impossible | 9/9 | 8/8 |
| 2,0 | impossible | impossible | 9/9 | 8/8 |

Here is standalone Python replay. A fixed subset works iff each opposite-output pair has distance greater than 2L+E. The adaptive recursion retains feasible profiles by their exact lie count; a received erasure changes no profile, but removes that physical probe. A state with no feasible profile is vacuously resolved. Induction on the number of available probes proves the recurrence is exact.

```python
from functools import lru_cache

A,B,C=tuple(sum(((i>>j)&1)<<i for i in range(8)) for j in range(3))
D=B^C
F=(255^A)&D
G=A^B^C
bank=(A,A,B,B,C,C,F,F)

def solve(probes,L,E):
    @lru_cache(None)
    def dp(s, left, erasures):
        possible=0
        for v in s: possible|=v
        if not (possible&F) or not (possible&(255^F)): return 0
        ans=99
        for j,mask in enumerate(probes):
            if not (left>>j)&1: continue
            rem=left^(1<<j)
            vals=[]
            for yes in (mask,255^mask):
                ss=tuple((v&yes) | ((s[i-1]&(255^yes)) if i else 0)
                         for i,v in enumerate(s))
                vals.append(dp(ss,rem,erasures))
            if erasures: vals.append(dp(s,rem,erasures-1))
            ans=min(ans,1+max(vals))
        return ans
    pairs=[(i,j) for i in range(8) for j in range(i)
           if ((F>>i)^(F>>j))&1]
    fixed=99
    for subset in range(1<<len(probes)):
        if all(sum(((m>>i)^(m>>j))&1 for k,m in enumerate(probes)
                   if (subset>>k)&1)>2*L+E for i,j in pairs):
            fixed=min(fixed,subset.bit_count())
    return dp((255,)+(0,)*L,(1<<len(probes))-1,E),fixed

for L,E in [(0,2),(0,3),(1,0),(1,1),(1,2),(2,0)]:
    print(L,E,[solve(bank+x,L,E) for x in ((),(D,),(G,),(D,G))])
```

This is for the finite joint-height seed certificate, not an added requirement on the existing zero-extra-read apex certificate, and not a prime-adjacency theorem.

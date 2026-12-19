# Sharp width for a bounded adjacent-swap alias of the first hot cell

Use positive half-gaps at most 6, at most two above 4, and first half-gap 1. Swap two unequal adjacent interior half-gaps of the same parity. Call the pair an alias if its left traces agree before their final entries, with each common entry at most 1, and exactly one final entry is greater than 1. These conditions preserve endpoints, all cell parities, the complete inventory, and total span. This is the adjacent-swap subclass of the [actual-prime witness](https://github.com/eliottcassidy2000/math/blob/549a411cb44013ae5e2e6a015c90c7c3ada54d05/research/gilbreath-seven-gap-first-crossing-prime-twin-audit.md), not a statement about arbitrary permutations or the anchored prime-2 wall.

| Width | Before wheel | Through 3 | Through 5 | Through 7 | Through 11 |
|---:|---:|---:|---:|---:|---:|
| 3–5 | 0 | 0 | 0 | 0 | 0 |
| 6 | 4 | 0 | 0 | 0 | 0 |
| 7 | 40 | 6 | 1 | 1 | 1 |
| 8 | 130 | 7 | 1 | 1 | 1 |
| 9 | 578 | 11 | 1 | 1 | 1 |

At width 6 each pair has one member covering all residues modulo 3. A prime block starting at 3 has first half-gap 1 and is the sole possible exception to this wheel, but its width-six half-gap word (1,1,2,1,2,1) is not one of the four candidates. Width 7 is therefore minimal and Euler's pair is the unique wheel survivor there. To see uniqueness also for actual primes, the only additional start introduced by the mod-5 cutoff is 5; its seven half-gaps (1,2,1,2,1,2,3) do not enter the pre-wheel list. Each survivor is fully admissible because larger primes exceed its number of marked offsets. The width-eight pair swaps the fourth and fifth half-gaps of (1,2,3,3,1,6,5,4), producing final heights 3 and 1. The width-nine pair swaps the sixth and seventh half-gaps of (1,2,1,2,4,3,5,6,1), producing 2 and 0.

A prime sieve on intervals ending by 100 million gives consecutive-window counts (8,4), (0,1), (0,0) for the three pairs in hot/cold order. Their marked-site counts ignoring interlopers are (23,17), (3,2), (2,1). The sole width-eight cold window starts at 1,090,877. The two width-seven first starts are 2,129,507 and 467,627. No claim is made about widths eight or nine above the scan.

## Replay

```python
from itertools import product
from itertools import accumulate
from math import isqrt

def wall(a):
    out = []
    while a:
        out.append(a[0])
        a = tuple(abs(x-y) for x,y in zip(a,a[1:]))
    return out

def offsets(a):
    return (0,*accumulate(2*x for x in a))

survivors = []
for w in range(3,10):
    counts = [0]*5
    for rest in product(range(1,7),repeat=w-1):
        a = (1,)+rest
        if sum(x>4 for x in a)>2:
            continue
        h = wall(a)
        if h[-1]<2 or max(h[:-1])>1:
            continue
        for j in range(1,w-2):
            if a[j]==a[j+1] or (a[j]-a[j+1])%2:
                continue
            b = a[:j]+(a[j+1],a[j])+a[j+2:]
            g = wall(b)
            if g[:-1]!=h[:-1] or g[-1]>1:
                continue
            counts[0] += 1
            for k,p in enumerate((3,5,7,11),1):
                if any(len({x%p for x in offsets(s)})==p for s in (a,b)):
                    break
                counts[k] += 1
            else:
                survivors.extend((a,b))
    print(w,counts)

N=10**8
C=bytearray(N//2+1)
C[0]=1
for p in range(3,isqrt(N)+1,2):
    if not C[p//2]:
        lo=p*p//2
        C[lo::p]=bytes([1])*((len(C)-1-lo)//p+1)
for a in survivors:
    O=offsets(a)
    holes=set(range(2,O[-1],2))-set(O)
    first=None
    marked=consecutive=0
    for p in range(3,N-O[-1]+1,2):
        if any(C[(p+x)//2] for x in O):
            continue
        marked+=1
        if not all(C[(p+x)//2] for x in holes):
            continue
        consecutive+=1
        if first is None:
            first=p
    print(a,first,marked,consecutive)
```

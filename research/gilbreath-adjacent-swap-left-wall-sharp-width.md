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


## Actual prime realizations at widths eight and nine

The 100-million ceiling was only a first pass. A wheel through 19 followed by exact trial division finds both pairs, with the first start in each case:

| Width | Hot first start | Cold first start | Final left heights |
|---:|---:|---:|---:|
| 8 | 529,548,191 | 1,090,877 | 3 and 1 |
| 9 | 304,502,831 | 3,711,420,101 | 2 and 0 |

The previous 100-million counts are unchanged. These are translated windows; the width-nine hot case first crosses at depth eight, while its swapped counterpart stays binary through that depth.

### Certificates

- Start 529548191. Primes: 529548191, 529548193, 529548197, 529548203, 529548209, 529548211, 529548223, 529548233, 529548241. Odd omitted offsets and proper divisors: 4:3, 8:8609, 10:3, 14:5, 16:3, 22:3, 24:5, 26:11, 28:3, 30:19, 34:3, 36:13, 38:7, 40:3, 44:5, 46:3, 48:11.
- Start 1090877. Primes: 1090877, 1090879, 1090883, 1090889, 1090891, 1090897, 1090909, 1090919, 1090927. Odd omitted offsets and proper divisors: 4:3, 8:5, 10:3, 16:3, 18:5, 22:3, 24:7, 26:11, 28:3, 30:17, 34:3, 36:23, 38:5, 40:3, 44:13, 46:3, 48:5.
- Start 304502831. Primes: 304502831, 304502833, 304502837, 304502839, 304502843, 304502851, 304502857, 304502867, 304502879, 304502881. Odd omitted offsets and proper divisors: 4:3, 10:3, 14:5, 16:3, 18:7, 22:3, 24:5, 28:3, 30:13, 32:7, 34:3, 38:11, 40:3, 42:19, 44:5, 46:3.
- Start 3711420101. Primes: 3711420101, 3711420103, 3711420107, 3711420109, 3711420113, 3711420121, 3711420131, 3711420137, 3711420149, 3711420151. Odd omitted offsets and proper divisors: 4:3, 10:3, 14:5, 16:3, 18:11, 22:3, 24:5, 26:17, 28:3, 32:61, 34:3, 38:7, 40:3, 42:3779, 44:5, 46:3.

To establish the first starts, in the previous replay replace the sieve scan with the following per-word loop. For starts larger than 19, marked primes must all avoid the wheel primes; enumeration by increasing blocks and increasing residues is therefore exhaustive. Trial division also handles small starts directly.

```python
def prime(n):
    if n<2: return False
    if n%2==0: return n==2
    return all(n%d for d in range(3,isqrt(n)+1,2))

Q=(2,3,5,7,11,13,17,19)
from math import prod
M=prod(Q)
ok=bytearray([1])*M
for q in Q:
    ok[::q]=bytes(M//q)
units=[i for i in range(1,M,2) if ok[i]]

def first_start(a,N):
    O=offsets(a)
    J=sorted(set(range(2,O[-1],2))-set(O))
    def good(s):
        return all(prime(s+x) for x in O) and not any(prime(s+x) for x in J)
    for s in range(3,20,2):
        if s+O[-1]<=N and good(s): return s
    R=[r for r in units if all(ok[(r+x)%M] for x in O)]
    for k in range(0,N+1,M):
        for r in R:
            s=k+r
            if 19<s and s+O[-1]<=N and good(s): return s
for a in survivors[2:]: print(a, first_start(a,10**10))
```

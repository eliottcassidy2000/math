# Bounded-gap prime runs from Erdős covering wheels

A run of size N means N consecutive primes, all N−1 intervening ordinary prime gaps at most H. This is an upper bound for actual prime runs, not just a prime-admissibility statement. It also applies to a specified signed gap-difference word whenever all its gaps meet the same cap.

## New finite certificate

| H | Largest fully admissible template | Unconditional actual upper | Actual witness (count, inclusive endpoints) |
|---:|---:|---:|:---|
| 2 | 2 | 4 | 4, 2–7 |
| 4 | 6 | 9 | 9, 2–23 |
| 6 | 19 | 24 | 24, 2–89 |
| 8 | 41 | 41 | 30, 2–113 |
| 10 | 75 | 75 | 30, 2–113 |
| 12 | 165 | 165 | 38, 541–773 |

The first three actual bounds are attained. For 8, 10 and 12, Dickson's conjecture gives equality with 41, 75 and 165, respectively; it does not bound where the examples first appear. The witness column is from a direct sieve through 20,000,000 and is not a global lower-bound optimization.

### Why the finite algorithm is exhaustive

On the circular wheel modulo P = product of the primes up through z, break the ordered unit list at all gaps exceeding H (cut at one of these seams before unrolling). A fully admissible template has a translate avoiding zero simultaneously at the wheel primes, by CRT applied to one missing residue at each. It thus occurs as a subsequence in one component, up to translation by P. Start with each entire component B. If B covers every residue at a prime q > z, any admissible child must omit at least one residue r there. Branch on r, delete that entire class, and split at every new gap > H. Discarding points inside a forbidden gap cannot reconnect a component. Earlier cleared prime tests stay clear under deletion. Test no primes above |B|: they cannot be covered. Consequently when every test passes, B itself is an admissible witness. This is not a greedy approximation: it allows nonconsecutive survivors of the rough wheel, and exactly maximizes attainable length.

For actual primes starting above z, the unrefined wheel already bounds the cardinality by M, its largest component. If the run starts above max(z,M), then every prime q ≤ M is smaller than every element in the run, so the actual run is an admissible template. The remaining starts are a finite direct check. For z=13 the M values are 2,6,19,42,107,253; the early maxima are 4,9,24,30,30,32, respectively. The independent choice z=17 gives the same admissible maxima and actual upper bounds.

Under Dickson, any admissible template B shifted to have minimum zero can be realized with no unlisted primes between its extrema: for each missing offset t, take its own auxiliary prime q_t > diam(B) and require the shift x ≡ −t mod q_t. None of the wanted forms is zero at these added moduli. Parameterize the resulting CRT progression; all listed affine forms are jointly admissible, and for large parameter the unlisted offsets are strictly larger than their assigned divisor. Dickson now applies to the listed forms only. This argument can add independently any already specified congruences that keep all wanted entries units at their moduli. It does not apply to the Gilbreath wall anchored at prime 2.

### Replay (Python)

```python
from math import prod, isqrt
from bisect import bisect_right

def primes(n):
    f = bytearray(n+1)
    for p in range(2,isqrt(n)+1):
        if not f[p]:
            f[p*p:n+1:p] = b'\x01' * ((n-p*p)//p+1)
    return [p for p in range(2,n+1) if not f[p]]

Q = primes(10000)
def certificate(H,z):
    base = [p for p in Q if p <= z]
    P = prod(base)
    f = bytearray(P)
    for p in base:
        f[0:P:p] = b'\x01' * (P//p)
    a = [i for i in range(1,P) if not f[i]]
    s = next(i for i in range(len(a))
             if a[(i+1)%len(a)] + (P if i+1==len(a) else 0) - a[i] > H)
    a = a[s+1:] + [x+P for x in a[:s+1]]
    def split(b):
        start=0
        for j in range(1,len(b)+1):
            if j==len(b) or b[j]-b[j-1] > H:
                yield b[start:j]
                start=j
    blocks = sorted(split(a),key=len,reverse=True)
    M = len(blocks[0])
    assert M < Q[-1]
    best=[]
    def visit(b,i):
        nonlocal best
        if len(b) <= len(best): return
        while Q[i] <= len(b):
            p=Q[i]
            i+=1
            if len({x%p for x in b}) != p: continue
            for r in range(p):
                for c in split([x for x in b if x%p != r]):
                    visit(c,i)
            return
        best=b
    for b in blocks: visit(b,len(base))
    early = 0
    for i in range(bisect_right(Q,max(z,M))):
        j=i+1
        while j<len(Q) and Q[j]-Q[j-1] <= H: j+=1
        assert j<len(Q)
        early=max(early,j-i)
    return M,len(best),early,max(early,len(best))
for h in (2,4,6,8,10,12):
    print(h,certificate(h,13),certificate(h,17))
```

## Transfer from a long covering interval to a short prime run

Let Y(z) be the maximal length of an interval covered by one class for each prime up to z, the covering function in Erdős #687/#929. By CRT the covered interval gives a hole in the units modulo P(z), repeated every P(z), not just one large gap at an untracked height. If Y(z) ≥ H, a run with maximum gap ≤ H starting above z cannot cross one of these holes: jumping over H consecutive covered integers takes an increment of at least H+1. Hence its span is less than P(z). The same is true after the run passes z when it started lower; there are at most π(z) initial exceptions. For even prime gaps away from 2, the exact finite computation uses actual unit-gap length, which can sometimes improve this convenient cutoff by one.

In particular the lower covering bound Y(z) ≫ z log z log_3 z / log_2 z in [Ford–Green–Konyagin–Maynard–Tao, (1.2)](https://arxiv.org/abs/1412.5029) gives, by taking z a sufficiently large fixed multiple of H log_2 H/(log H log_3 H) and using log P(z) = θ(z) = O(z),
    
    log(maximum bounded-gap prime-run size) ≪ H log_2 H/(log H log_3 H).

So an improved *lower* bound for the covering problem improves an *upper* bound for every capped prime-run problem. An upper bound on Y(z) instead controls only the rough-wheel gaps and cannot supply intervening actual primes.

## Gilbreath boundary

A depth-d interior cone in the first-difference row needs d+1 consecutive gaps, hence d+2 consecutive primes. If the run cap is H, a cold cone (all its source gaps ≤ H) can have height at most R(H)−2, where R(H) bounds the number of primes. Thus every depth-40 cone anchored in the prime-gap row sees a gap >8; cap 8 gives R(8)≤41, so depth 39 is the last height not excluded by this test. Dividing gaps by 2 gives the same statement for half-gap cap 4 away from the exceptional first gap. This is a source-cone statement, not a bound on the absolute differences after cancellation, and not a proof of the Gilbreath wall. The remaining task for that route is to show which hot sources must contribute to a wall failure despite cancellation. The [affine-phase wheel budget](https://github.com/eliottcassidy2000/abstract-structures/blob/4602a780be8a3da54eed587b9225e722c500eac9/concepts/guarded-computation/gilbreath-wheel-redei-affine-phase-budget.md) supplies a separate signed-pattern filter inside any capped component.

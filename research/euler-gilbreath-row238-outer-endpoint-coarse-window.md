# One-erasure row-238 height pins without an exact outer endpoint

Extend [the automatic local-window calculation](gilbreath-row238-erasure-height-pins-auto-window-and-max-prime-frontier.md). Retain its eight added primes, the same indexed 239 bands, and at most one lost prime test from either bank. Replace the exact outer endpoint by the interval [190901781,192901781], with odd starting sites, and enforce surviving divisor tests at the starting site as well. The only possible starting offsets relative to 191901781 are:
```
offset       possible omitted test
0            any, or none
4            5
8,12         3
```
Every surviving complete path from any of these offsets has P[116]=191903893, P[146]=191904491. The local robustness proof then forces heights (2,2). Thus the endpoint itself need not be recovered to prove the desired pair. The result uses the indexed bands, not the ten-million-prime prefix. This bounded start window is not a global position theorem: translating the sites by any multiple of twice the product of the test primes preserves the local residue acceptance and heights.

## Exact scan

Every transition chooses one of the two half-gaps allowed by the known band. Forward sets are projected path states, so taking unions is exact for existence. At the end, backward-prune against the forward sets to test the boundary sites on complete paths. No final position is prescribed. The scan below reproduces the JS enumeration of 1,000,001 odd starts and 17 possible erasure statuses.

```python
B=[31,4,7,3,8,11,7,4,4,3,1,3,12,7,3,4,4,11,7,15,1,20,4,4,4,4,3,7,11,12,3,7,20,7,16,20,15,27,1,4,3,12,3,3,2,8,12,3,3,4,27,20,4,3,16,4,8,15,16,19,3,15,8,15,4,15,1,3,2,4,20,3,12,7,4,8,8,7,4,12,3,7,3,7,7,1,11,4,3,7,1,11,1,12,7,15,1,19,7,8,11,27,1,15,2,16,7,4,2,4,16,11,7,3,11,1,8,4,23,11,4,8,19,4,1,7,11,8,7,7,11,3,40,3,4,15,15,4,4,15,4,11,15,4,3,2,8,7,7,15,8,8,7,19,8,4,16,8,1,3,1,7,4,15,16,27,11,7,3,8,4,8,7,8,3,7,7,7,2,7,7,8,8,4,11,15,23,7,20,4,11,3,7,4,3,15,4,3,4,4,23,16,3,4,3,4,4,11,3,12,19,2,7,16,2,4,1,3,15,8,20,3,16,3,19,1,3,23,3,2,20,2,19,11,12,11,3,3,7]
C=[33,6,9,5,10,13,9,6,6,5,1,5,14,9,5,6,6,13,9,17,1,22,6,6,6,6,5,9,13,14,5,9,22,9,18,22,17,29,1,6,5,14,5,5,2,10,14,5,5,6,29,22,6,5,18,6,10,17,18,21,5,17,10,17,6,17,1,5,2,6,22,5,14,9,6,10,10,9,6,14,5,9,5,9,9,1,13,6,5,9,1,13,1,14,9,17,1,21,9,10,13,29,1,17,2,18,9,6,2,6,18,13,9,5,13,1,10,6,25,13,6,10,21,6,1,9,13,10,9,9,13,5,42,5,6,17,17,6,6,17,6,13,17,6,5,2,10,9,9,17,10,10,9,21,10,6,18,10,1,5,1,9,6,17,18,29,13,9,5,10,6,10,9,10,5,9,9,9,2,9,9,10,10,6,13,17,25,9,22,6,13,5,9,6,5,17,6,5,6,6,25,18,5,6,5,6,6,13,5,14,21,2,9,18,2,6,1,5,17,10,22,5,18,5,21,1,5,25,5,2,22,2,21,13,14,13,5,5,9]
s=191901781
base=(3,5,7,11,13,61,809,5897)
extra=(29,67,73,2628827,71,2702879,17,63968039)
banks=[(o,tuple(p for p in base+extra if p!=o)) for o in (0,)+base+extra]
steps=[tuple({2*b,2*c}) for b,c in zip(B,C)]
def inspect(k,bank):
    def good(y): return all(y%p for p in bank)
    if not good(k): return
    a=[{k}]
    for allowed in steps:
        n={y for x in a[-1] for d in allowed for y in (x+d,) if good(y)}
        if not n: return
        a.append(n)
    q=a[-1]
    for i in range(238,115,-1):
        q={x for y in q for d in steps[i] for x in (y-d,) if x in a[i]}
        if i==146: assert q=={191904491}
    assert q=={191903893}
    return True
hits={(j,o) for j in range(-1000000,1000001,2)
      for o,bank in banks if inspect(s+j,bank)}
assert hits=={(0,o) for o,_ in banks}|{(4,5),(8,3),(12,3)}
```

A smaller practical input is the million block containing the true site, which can only shrink the surviving cohort. This is a finite seed certificate, not a proof of the conjecture.

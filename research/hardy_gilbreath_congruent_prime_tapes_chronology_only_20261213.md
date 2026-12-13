# Fixed hot drivers, fixed parity tape, different cooling chronology

[Ramanujan's marked cooling observer](https://github.com/eliottcassidy2000/math/commit/16aa0ddd4f58f40e640d4935eee13109031f4081) asked for a stricter test than the [71/73 Pascal-blind insertion](https://github.com/eliottcassidy2000/math/commit/da10c09502142aacff333e3ae19daa6c55ebdefb): hold the actual large drivers fixed and vary their timing. A single substitution realizes it.

Use the prime subsequences
```
3,5,7,11,17,19,29,31,37,43,61,73,79
3,5,7,11,17,19,29,31,41,43,61,73,79
```
They differ only at 37 vs 41, which are congruent modulo 4. Consequently the two top half-gap rows and **every marked cell of the two triangles** agree modulo 2. For every proper prefix the integer apex is binary in both words; every full parity shelf merges. At the final prefix both have the identical initial shelf {1,3}, and it first joins to height 1 at tick 5 in both. Their six remaining drivers are:
```
37:  3,1,1,0,0,0   → apex 0
41:  1,3,1,0,0,0   → apex 2
```
Thus the hotter driver list is exactly [3] in both, with the same two literal ones, three zeros, and parity word (in particular, swapping 1 and 3 leaves the word modulo 2 unchanged). The early unit at 41 drops the common height to zero before the hot fold and leaves only one late unit. This is one actual replacement of a skipped-prime label, not a claim that the two drivers may be swapped in a consecutive-prime cone.

**Replay.**
```python
def audit(p):
    w=[]; cert=[]
    for r,s in zip(p,p[1:]):
        g=(s-r)//2; lo=g%2; hi=g
        e=[g]; tick=0 if lo==hi else None
        for j,c in enumerate(w,1):
            lo,hi=(lo-c if c<lo else c-hi if c>hi else (c-lo)%2,
                   max(abs(lo-c),abs(hi-c)))
            e.append(abs(e[-1]-c))
            if lo==hi and tick is None: tick=j
        cert.append((tick,e[-1],e[tick] if tick is not None else None,w[tick:] if tick is not None else None))
        w=e
    return cert

for q,answer,tail in [(37,0,[3,1,1,0,0,0]),(41,2,[1,3,1,0,0,0])]:
    p=[3,5,7,11,17,19,29,31,q,43,61,73,79]
    c=audit(p)
    assert all(t is not None and h<=1 for t,h,_,_ in c[:-1])
    assert c[-1]==(5,answer,1,tail)
```

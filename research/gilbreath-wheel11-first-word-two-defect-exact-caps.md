# The two-defect optimum for the first wheel-11 exclusion

The [first 27-letter unit-difference word rejected by wheel 11](https://github.com/eliottcassidy2000/math/blob/e40e48b6b9fdbb585ee9f7aacf6d4462ee4020fb/research/gilbreath-unit-half-gap-wheel-7-11-new-exclusions.md) is 121121211221122112121122121 (up to the listed symmetries). The [one-defect caps](https://github.com/eliottcassidy2000/math/blob/1752029e29f3f9de21b6369f4254fa85c98c6bee/research/gilbreath-wheel1155-word-minimum-cap-versus-one-defect.md) are 47 and 38 for common absolute half-gap difference residues 1 and 2. Allowing a second defect drops these sharp caps to **19 and 17**, respectively. A defect means an absolute difference larger than the least positive representative of its specified residue.

```
c=1: 11,10,9,8,7,8,7,6,5,18,19,18,17,18,19,18,17,16,17,13,12,11,12,13,14,13
c=2: 5,7,9,11,13,11,13,15,17,15,13,15,17,15,4,6,8,10,5,7,9,11,9,7,5,7
```

The two above-minimum differences are 13 and 4 for c=1, and 11 and 5 for c=2. At primes (2,3,5,7,11,13,17,19,23) the cumulative double-gap offsets occupy (1,2,4,6,9,12,14,16,16) and (1,2,4,6,10,12,15,17,17) classes, respectively. An initial residue of 11566 or 10069 modulo 15015 gives the prescribed mod-three word and avoids all wheel primes. The other phases can then be glued by CRT; any prime above 27 has a spare class automatically. This fixes the gap sequence once for all places. It does not establish unconditional consecutive-prime occurrence.

For necessity, at each proposed cap retain (residue of the current prime mod 1155, previous actual half-gap, defects used). This exact computation finds no one- or two-defect witness at caps 18 and 16 respectively. Smaller caps were included.

```python
from math import gcd
w = tuple(map(int, "121121211221122112121122121"))
def states(B,c,W=1155):
    S={(r,0,0) for r in range(1,W) if r%3==w[0] and gcd(r,W)==1}
    for x in w[1:]:
        T=set()
        for r,h,e in S:
            for g in range(1,B+1):
                d=abs(g-h) if h else c
                s=(r+2*g)%W
                if d%3==c and e+(d!=c)<=2 and s%3==x and gcd(s,W)==1:
                    T.add((s,g,e+(d!=c)))
        S=T
    return S
assert not states(18,1)
assert not states(16,2)
```

Three comparison mechanisms: [the affine phase budget](https://github.com/eliottcassidy2000/abstract-structures/blob/aedd6699756f00a087bf87a7cd9bf4bd1f8fc1db/concepts/guarded-computation/gilbreath-wheel-redei-affine-phase-budget.md) lets the starting gap vary placewise, whereas here that gap is an actual shared mark; the [crown budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crown-shared-high-low-shadow-budget.md) keeps competing costs on the same named witness; [acyclic fold chambers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/acyclic-fold-chambers-triangle-and-long-cycle-gluing.md) distinguish choosing a legal sequence of signs from controlling its integer heights. In this calculation the word fixes the signs; the larger magnitudes buy the missing phases.

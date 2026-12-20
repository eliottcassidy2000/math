# The bounded half-gap ladder: 14 → 27 → 28

The actual length-nine witness [reported by Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/cf53674a9f402268cd805c5a9feaab6606ced567/abstract-concepts/gilbreath-cap-nine-length-nine-ten-billion.md) already has half-gap cap eight. The height-independent admissibility model tells a different story: **eight rather than nine is the decisive cap** for a much longer third-difference run. Below are sharp maxima in the all-prime admissibility sense, with minimum original-coordinate span at the maximum in parentheses. A dash means no positive-length run in that residue lane. The residue is that of the second difference row modulo 3.

| Half-gap cap | Lane 0 | Lane 1 | Lane 2 |
|---:|---:|---:|---:|
| ≤4 | — | — | — |
| 5 | 8 (82) | — | — |
| 6 | 10 (106) | 2 (40) | — |
| 7 | 14 (146) | 7 (68) | — |
| 8 | 27 (312) | 7 (68) | 6 (62) |
| 9 | 28 (330) | 9 (90) | 6 (62) |

In lane zero at cap eight the shortest maximal word is unique up to reversal. In half-gap notation it is **848781518151876267848784812373**. The third row is not all threes: it has exactly three sixes, at positions 3, 12 and 25 (one-indexed). At cap seven the shortest maximal word is **37651545154515673** and its third row is fourteen threes. The earlier [cap-nine wheel result](https://github.com/eliottcassidy2000/abstract-structures/blob/c7498d876d22b8edb768f9b46cc3ed1e6b052e29/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md) gives the upper endpoint of this ladder. At length nine specifically, cap seven needs span at least 90; caps eight and nine both admit span 76. Thus moving from cap eight to nine does not buy a shorter nine-run.

## Exact replay and why it suffices

Project starting primes to p/2 modulo W=1155. A state (u,a,b,c) remembers terminal address and last three half-gaps, with its four sites units. Write D(a,b,c)=||a−b|−|b−c||. Appending h produces one third-row cell, legal iff u+h is a unit, the new D has the same residue, and the two D values differ. Keep only the cheapest span per state at a given length: future allowed moves depend solely on this state, and cost is additive. Count ties to locate shortest maximal tapes. At cap eight lane zero the two minimum phase-and-word pairs must be precisely the given word and its reversal, since the two words differ and reversal negates/rebases the appropriate unit addresses.

The following Python replay gives the maxima, spans and minimum witnesses. Each extracted maximizing word is checked against all primes through its number of sites; above that cutoff it cannot cover every residue. This certifies all-prime admissibility and makes the wheel bounds sharp within that model. It also gives conditional sharpness for consecutive primes via Dickson's conjecture, using the omitted-site blockers of the cap-nine source. Nothing in the proof establishes actual long runs at unknown heights.

~~~python
from itertools import product

W=1155
def unit(u): return all(u%p for p in (3,5,7,11))
def D(a,b,c): return abs(abs(a-b)-abs(b-c))
def prime(p): return p>=2 and all(p%d for d in range(2,p) if d*d<=p)
def envelope(H,r):
    A={(u,a,b,c):(a+b+c,1,str(a)+str(b)+str(c))
       for u in range(W) if unit(u)
       for a,b,c in product(range(1,H+1),repeat=3)
       if all(unit(u-v) for v in (c,c+b,c+b+a)) and D(a,b,c)%3==r}
    out=[]
    while A:
        s=min(z[0] for z in A.values())
        Z=[(n,w) for d,n,w in A.values() if d==s]
        out.append((2*s,sum(n for n,w in Z),Z[0][1]))
        B={}
        for (u,a,b,c),(d,n,w) in A.items():
            y=D(a,b,c)
            for h in range(1,H+1):
                z=D(b,c,h)
                if not unit(u+h) or z%3!=r or z==y: continue
                k=((u+h)%W,b,c,h)
                if k not in B or d+h<B[k][0]:
                    B[k]=(d+h,n,w+str(h))
                elif d+h==B[k][0]:
                    d0,n0,w0=B[k]
                    B[k]=(d0,n+n0,w0)
        A=B
        assert len(out)<=29
    return out
ceiling=[[0,0,0],[8,0,0],[10,2,0],[14,7,0],[27,7,6],[28,9,6]]
span=[[8,12,14],[82,12,14],[106,40,14],[146,68,14],[312,68,62],[330,90,62]]
for H in range(4,10):
    for r in range(3):
        E=envelope(H,r)
        assert (len(E)-1,E[-1][0])==(ceiling[H-4][r],span[H-4][r])
        O=[0]
        for h in map(int,E[-1][2]): O.append(O[-1]+2*h)
        assert all(len({o%p for o in O})<p for p in range(2,len(O)+1) if prime(p))
assert envelope(8,0)[-1][1]==2
assert [envelope(H,0)[9][0] for H in (7,8,9)]==[90,76,76]
~~~

The [cap-nine carrier erosion law](https://github.com/eliottcassidy2000/math/blob/ef3a93ad9594a81f43e277bd0de88907a4680324/research/gilbreath-cap-nine-carrier-exact-erosion-law.md) tracks extinction after projection; the span refinement instead needs min-plus costs on surviving marked states. [Tribonacci boundary gluing](https://github.com/eliottcassidy2000/math/blob/7d4a8cea3c7cfc17553cd1219989219c8653fccd/03-artifacts/drafts/tribonacci-web-research.md) supplies the three-coordinate seam viewpoint. [The actual prime census](https://github.com/eliottcassidy2000/math/blob/7547d5db2c911283f3a6663ca506ed9b366807be/research/weil-gilbreath-cap-nine-sharp-nine-through-ten-billion.md) keeps the separate adjacency test that the admissibility graph lacks.

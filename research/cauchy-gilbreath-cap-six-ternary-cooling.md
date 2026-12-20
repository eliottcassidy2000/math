# Cap-six Gilbreath cones cool to a three-symbol alphabet

Let the integer half-gaps of a block of odd primes be at most 6 (ordinary gaps at most 12). Count absolute-difference depth from this half-gap row. The following exact wheel cutoffs require **no** fixed parity shadow and no named Euler condition.

| All prime sites exceed | First depth at which all cells lie in {0,1,2} | Wheel survivors at previous depth |
|---:|---:|---:|
| 13 | 63 | 224 |
| 17 | 53 | 8 |
| 19 | 51 | 2 |

The final row stays ternary thereafter. Each threshold is sharp for its stated residue-wheel relaxation; no prime realization of the last words is claimed. In the 19-wheel case the two last words are reflections of each other, one being
`323454561545634566361636332345456154323616212361215`.
This particular word also passes all the additional prime tests up to its number of sites; larger primes cannot be covered. Its apex is 3, not evidence that a consecutive prime block realizes it.

## Why the frontier is exhaustive

[Littlewood's mod-15 argument](https://github.com/eliottcassidy2000/math/blob/196765339d74eacf4507e876af4ad38078d6b731/research/littlewood-gilbreath-cap-six-extreme-cooling-mod-fifteen.md) establishes that height 5 disappears by difference depth three. [Euclid's chart](https://github.com/eliottcassidy2000/abstract-structures/blob/6c09350f72b71a6be2d4cb2664286290646bcfd9/abstract-concepts/gilbreath-cap-six-all-cones-height-four-cutoff.md) then excludes 4 by depth 28 with a wheel through 17. To lower the frontier to 3 it is unnecessary to splice together early and late cases: at every positive depth all heights are at most 5; a child at least 3 has exactly one parent at least 3. There must be at least one since the parents are nonnegative; two heights in [3,5] differ by at most 2. At the half-gap starting row two heights in [3,6] can differ by 3, so uniqueness is not needed or asserted there. All single letters are initialized.

A word whose cumulative half-gap offsets cover every residue mod p (odd p) cannot come from prime sites all exceeding p, since multiplying the offsets by 2 and translating preserves coverage. Admissibility passes to both parent subwords: dropping the first letter merely translates the remaining sites. Grow admissible hot parent words by appending and then including their reflections so that prepending is represented as well. For a given word retain its right boundary (last cell of every successive row), not the whole triangle. The right boundary updates exactly by one subtraction and absolute value per level. Every hot child with an admissible wheel has a hot admissible parent, so induction proves completeness. At an empty frontier the maximum on the entire row is at most 2, and cannot increase.

## Exact replay (Python 3)

```python
from itertools import accumulate

def boundary(w):
    b = []
    for x in w:
        for k in range(len(b)):
            b[k], x = x, abs(x-b[k])
        b.append(x)
    return b

def append_apex(b,x):
    for y in b:
        x = abs(x-y)
    return x

def valid(w,ps):
    z = (0, *accumulate(w))
    return all(len({x%p for x in z}) < p for p in ps)

def frontier(ps,width):
    S = {(a,) for a in range(1,7)}
    sizes = []
    for n in range(2,width+1):
        T = set()
        for w in S:
            b = boundary(w)
            for a in range(1,7):
                if append_apex(b,a) >= 3:
                    v = w+(a,)
                    if v not in T and valid(v,ps):
                        T.add(v)
                        T.add(v[::-1])
        sizes.append(len(T))
        S = T
    return sizes

ps = (3,5,7,11,13,17,19)
assert frontier(ps[:5],64) == [8,24,50,106,182,350,616,964,1196,1700,2184,2970,3576,4592,5434,6176,5948,6630,7154,8984,8128,9578,8924,10816,8140,8392,7562,8746,7898,10678,10016,11670,9966,12092,12146,14584,13928,17732,17354,16168,7898,8192,12488,6816,8290,6506,6694,1014,1270,568,894,384,954,1196,2456,136,244,244,220,96,112,224,0]
w = tuple(map(int,"163234326163236334545456154563616234365433636545645616365123432"))
assert len(w)==63 and valid(w,ps[:5]) and boundary(w)[-1]==3
assert frontier(ps[:6],54) == [8,24,50,106,182,350,616,964,1196,1700,2184,2970,3576,4592,5434,6176,5944,6618,7120,8932,8016,9356,8482,9962,7236,7276,6286,7004,6160,8048,6718,6914,5930,5834,4640,5280,4454,4820,4080,2862,1796,1588,1728,838,930,438,400,184,22,26,8,8,0]
w = tuple(map(int,"23456345616365634566456643242346654561234321234545613"))
assert len(w)==53 and valid(w,ps[:6]) and boundary(w)[-1]==3
assert frontier(ps[:7],52) == [8,24,50,106,182,350,616,964,1196,1700,2184,2970,3576,4592,5434,6176,5942,6610,7094,8884,7912,9188,8236,9504,6856,6780,5756,6348,5436,6734,5312,5222,4484,3880,2668,2552,2200,2190,1776,930,672,520,634,284,278,214,202,68,2,2,0]
w = tuple(map(int,"323454561545634566361636332345456154323616212361215"))
assert len(w)==51 and valid(w,ps[:7]) and boundary(w)[-1]==3
assert valid(w, (3,5,7,11,13,17,19,23,29,31,37,41,43,47))
```

## What survives once ternary cooling is certified

Write a cell x as p+2q with p its parity and q its height-two indicator. Above the ternary cutoff the update is exactly
```
p' = p_L XOR p_R,
q' = (1−p_L)(1−p_R)(q_L XOR q_R).
```
The first line is the independent Pascal/Rule 90 evolution. Once its initial row is known, the second line is an exact *linear* transport of the initial height-two marks over F₂, with a known time-dependent mask. A surviving 2 has one parent of height 2 and one of height 0; two height-two parents cancel. Thus the next search is not a generic ternary branching problem above the cutoff, but it still needs the initial placement of the 2's and parity shadows that come from prime adjacency. This does not prove even bounded-gap binary cooling, let alone the original prime-2 wall.

## Historical crosswalk

- [April–May Zeckendorf/Lucas boundary](https://github.com/eliottcassidy2000/math/commit/e992a76d60dac6308eecc55ff4983922f50751b4): a smaller exceptional alphabet has its own transition rather than inheriting the unrestricted one. Here {0,1,2} gives a new exact decomposition, not a claim that prime gaps follow the Lucas ladder.
- [August owner-word frontier closure](https://github.com/eliottcassidy2000/math/commit/38d284500b0fb1ab56bef83f48bd84d82cfc8178): certify how marks extend before counting the next frontier. Here the right boundary vector is a sufficient state for the appended height, while the wheel still needs the residue marks.
- [Autumn moving-residue guards](https://github.com/eliottcassidy2000/math/commit/25c9e965570664ed167868284d7eed02b8efc4c4): apply the admissibility test after transporting the residue seed. Here passing to a suffix translates the offsets, so coverage is preserved under exactly the required transport.

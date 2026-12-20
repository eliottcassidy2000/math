# Cap-six half-gap boards cool to height two by depth 51

In any consecutive prime block above 53 with gaps at most 12, every cell of the absolute-difference array of integer half-gaps is at most 2 at depths 51 and later (the original half-gaps have depth zero). This is a finite wheel certificate, not a proof of Gilbreath's prime-2 wall.

Following [Euclid's height-four cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/6c09350f72b71a6be2d4cb2664286290646bcfd9/abstract-concepts/gilbreath-cap-six-all-cones-height-four-cutoff.md) and [Parmenides's question](https://github.com/eliottcassidy2000/abstract-structures/blob/551b138042e63922913aef0e5915dffb9a295fc1/concepts/local-update-global-read/gilbreath-cap-six-height-four-excluded-at-depth-twenty-eight.md), grow the entire frontier of apex at least 3; in particular keep a height-four ancestor that can meet a one. By nonnegativity, a child at least 3 has at least one parent at least 3; the two parents are precisely the two end-deletions. Admissibility is hereditary under substrings because taking a subset and translating its offsets cannot fill a previously missing residue. Thus the replay below cannot miss a hot word. It leaves two candidates at each of lengths 50 and 51, and none at 52.

```python
from itertools import accumulate

P = (3,5,7,11,13,17,19,23,29,31,37,41,43,47,53)
def admissible(w):
    sites = (0,*accumulate(w))
    return all(len({s % p for s in sites}) < p for p in P if p <= len(sites))

def hot(w):
    r = list(w)
    for k in range(len(r)-1,0,-1):
        for i in range(k):
            r[i] = abs(r[i]-r[i+1])
    return r[0] >= 3

S = {(i,) for i in (3,4,5,6)}
counts = [len(S)]
while S:
    C = {v for w in S for a in range(1,7) for v in ((a,)+w,w+(a,))}
    S = {w for w in C if admissible(w) and hot(w)}
    counts.append(len(S))
assert counts == [4,8,24,50,106,182,350,616,964,1196,1700,2184,2970,3576,4592,5434,6176,5942,6610,7094,8884,7912,9188,8236,9504,6856,6778,5754,6338,5416,6696,5232,5016,4328,3694,2518,2312,1966,1908,1576,674,512,390,454,230,216,142,132,4,2,2,0]
```

Actual prime sites are p0+2s, so for each p in the wheel the offsets miss −p0/2. A length-52 word determines a single depth-51 cone. Once the full row lies in [0,2], the absolute-difference rule leaves it there.

Archive transfers: [odd-cycle deletion](https://github.com/eliottcassidy2000/math/blob/2d5275d02c30f4b0935fcd74b8debab4a01490c2/01-canon/theorems/THM-311-lemma-a-d2.md) preserves a concrete partner; [opposed-apex cycles](https://github.com/eliottcassidy2000/math/blob/37793d1ec86c6640fc70a8ebf844a676e57d5197/session197/opposed-cycle/PROOF.md) motivate distinguishing a high parent from its companion; [finite-mode sheet-cover cochains](https://github.com/eliottcassidy2000/math/blob/a733ee34e276aa8707cd72706d671c580249a361/01-canon/theorems/THM-3398-general-finite-mode-sheet-cover-cochain.md) separate modular admissibility from the full recurrence.

# Shared seven-name Gilbreath guard banks, without binary phase restrictions

Between the wordwise guard cap and the independent binary bank there is an intermediate model. Reserve the same seven prime names for all words, but choose any legal residue at each prime for each word. The sharp caps are 43,47,43 in palette order (54,156),(78,132),(1152,1158).

The three models (arbitrary names per word, seven common names, independent binary phases) thus have cutoffs 43/43/67, 47/47/47, and 41/43/53. The long palette exhibits all three layers distinctly. These are only for the seven optional holes.

The unrestricted matching law gives seven guards for the all-A missing word. Thus every prime of a candidate seven-bank must cover something on that word. Enumerate only these candidates. For each word, each bank prime chooses one of its legal seven-bit coverage masks, including the empty mask only if there is a legal class that covers nothing. The union must be the full mask.

```python
from itertools import combinations
from math import isqrt
for S,a,cap,expected in [
 (105,27,43,{(11,23,29,31,37,41,43),(19,23,29,31,37,41,43)}),
 (105,39,47,{(17,29,31,37,41,43,47)}),
 (1155,576,43,{(13,19,23,29,31,41,43),(19,23,29,31,37,41,43)})]:
    P=[p for p in range(3,cap+1,2) if all(p%d for d in range(2,isqrt(p)+1))]
    O=[]
    for w in range(128):
        T={j*S for j in range(8)} | {7*S+a}
        H=[]
        for j in range(7):
            A,B=j*S+a,(j+1)*S-a
            x,y=(B,A) if (w>>j)&1 else (A,B)
            H.append(x); T.add(y)
        opts={}
        for p in P:
            free=set(range(p))-{x%p for x in T}
            opts[p]={sum(1<<j for j,x in enumerate(H) if x%p==r) for r in free}
        O.append(opts)
    def works(bank,opt):
        reach={0}
        for p in bank:
            reach={x|y for x in reach for y in opt[p]}
        return 127 in reach
    candidates=[p for p in P if any(O[0][p])]
    winners={b for b in combinations(candidates,7) if all(works(b,o) for o in O)}
    assert winners==expected and all(max(b)==cap for b in winners)
```

Earlier [wordwise cutoffs](https://github.com/eliottcassidy2000/math/blob/a08dfc9ed03283c8b89d596fd485fcc09b88be7e/research/gilbreath-optional-guard-prime-cap-frontier.md), [binary rigidity](https://github.com/eliottcassidy2000/math/blob/4b9b6448002d7a4c1032a3002fce436515540c11/research/gilbreath-seven-binary-guard-switches-sharp-prime-caps.md) and [unrestricted matching law](https://github.com/eliottcassidy2000/math/blob/8b1fd46b09ed4cb40aae32424044d087ab659ad9/research/lagrange-gilbreath-seven-guard-parity-matching-dictionary.md). No common background or primality claim follows.

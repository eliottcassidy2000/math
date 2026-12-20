# The longest cap-nine Gilbreath wheel runs have rigid gap words

The [cap-nine cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md) gives ceilings 28, 9, 6 in the three preceding-row residue lanes. The exact catalog of extremizers, *including starting phases*, is:
```
lane    length   (word, phase) pairs   oriented gap words   up to reversal
 0        28             2                     2                  1
 1         9             2                     2                  1
 2         6            40                     6                  3
```
The phase throughout the graph is the coordinate of p/2 modulo 1155. In lane 0 choose the representative half-gap word
```
3732184878487626781518151878489
```
Its half-span is 165. It leaves just one allowed phase at each of 3,5,7,11,13,17. In the original unhalved coordinate any genuine occurrence above 17 must start at **72,461 modulo 255,255**, or at **182,464 modulo 255,255** for the reversed word. The reversal rule is x ↦ −x−330 for the starting prime, not just x ↦ −x. These conditions are necessary, not sufficient. The forced small-prime class leaves exactly 31 unselected even offsets whose compositeness must be explained by primes above 17.

For comparison, the oriented lane-1 pair is `293127332733` and its reverse, each with unique mod-1155 phase. The oriented lane-2 representatives are `618661866`, `183318331`, and `813381338`, plus their reversals. Their respective phase multiplicities are 12, 4 and 4 per orientation.

## Replay without carrying full words at every state

Use Euclid's [terminal masks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-depth-three-cap-nine-mod11-recurrent-masks.md), but retain the forward layer sets, then backtrack only from the final nonempty layer. Each predecessor edge is uniquely identified by its starting state and appended gap; a full traceback identifies its initial residue and all gaps. Equivalently, the following compact forward replay gives the same catalogs.
```python
from math import gcd
from itertools import product
def last_layer(r):
    W=1155
    D=lambda a,b,c:abs(abs(a-b)-abs(b-c))
    U=lambda x:gcd(x%W,W)==1
    G={}
    for u in range(W):
        if not U(u): continue
        for a,b,c in product(range(1,10),repeat=3):
            if D(a,b,c)%3==r and all(U(x) for x in (u-c,u-c-b,u-c-b-a)):
                G[u,a,b,c]=[
                    ((u+d)%W,b,c,d) for d in range(1,10)
                    if U(u+d) and D(b,c,d)%3==r and D(b,c,d)!=D(a,b,c)]
    H={v:{tuple(v[1:])} for v in G}
    while True:
        J={}
        for v,A in H.items():
            for w in G[v]:
                J.setdefault(w,set()).update(a+(w[-1],) for a in A)
        if not J: break
        H=J
    return [(word,(v[0]-sum(word))%W) for v,A in H.items() for word in A]
assert [(len(A[0][0])-3,len(A),len(set(w for w,_ in A)))
        for A in map(last_layer,range(3))] == [(28,2,2),(9,2,2),(6,40,6)]
```
The terminal phase and word determine the initial phase by their summed displacement, so sets in the forward replay cannot collapse distinct paths of the same phase. For the printed lane-0 word the unique half-coordinate phases at 3,5,7,11,13,17 are respectively 1,3,2,2,6,12, giving 163858 modulo their product. Multiply by two for the original coordinates and reduce. This is a finite interior result, not an estimate for the prime-2 wall.

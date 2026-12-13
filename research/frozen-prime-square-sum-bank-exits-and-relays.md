# Exiting and rejoining the frozen first-25-prime square-sum bank

The [arithmetic atlas](https://github.com/eliottcassidy2000/math/blob/5ea72a8ccf0a531a8be42c46a7e327c40af3623e/05-knowledge/results/first25_prime_pi_840_clock_20261204/README.md) gives 43 + 101 = 144. Start from the [square-sum continuation card](https://github.com/eliottcassidy2000/abstract-structures/blob/7490caa0ccc9d9a0f3b5500dbe9b8673b13d3b19/abstract-concepts/square-sum-availability-graceful-use-tiling-fibers.md): available contact and usable continuation are separate registers. Here we keep literal primes, not ordinal labels. The bank B is the set of primes at most 97; adjacency requires distinct labels with square sum.

## Three stopping times
The bank has one 22-vertex component and three isolates. For an isolate, a *first exit* is its least prime neighbor above 97. A *first return* is the least prime cutoff at which it can reach another bank vertex using primes no larger than the cutoff. Witnesses terminate when they first reach the rest of the bank.

| Isolate | First exit | First return | Witness |
|---:|---:|---:|---|
| 37 | 107 | 107 | 37–107–89 |
| 43 | 101 | 223 | 43–101–223–2 |
| 67 | 257 | 257 | 67–257–227–29 |

Immediately below the return cutoffs the isolate components are respectively {37}, {43,101}, {67}. In particular the very first outside prime repairs a degree deficit at 43, but not a connectivity deficit. Contracting the old 22-vertex component, not all of B, is a valid optimization for the return read.

A third read removes all other bank vertices and permits only outside relays between two named isolates. The pair cutoffs for (37,43), (37,67), (43,67) are respectively **383, 419, 419**. Witness for the first: 37–107–293–383–101–43. Witness for the second: 37–107–149–251–233–167–157–419–257–67. Concatenating the two witnesses gives a path for the third. These delays cannot be recovered from the list of three exit primes alone.

## Complete all-height multiple-contact census
For distinct p<r in B, a shared outside contact q has q+p=s², q+r=t². Thus (t−s)(t+s)=r−p. Conversely choose positive factors u<v with uv=r−p and equal parity, set s=(v−u)/2, and keep q=s²−p when prime and above 97. So this is a finite all-height proof, not an assumption that the finite scan caught all outside contacts.

Exactly fifteen outside primes have two or more bank neighbors:

| q | Bank neighbors | q | Bank neighbors |
|---:|---|---:|---|
| 107 | 37,89 | 113 | 31,83 |
| 137 | 7,59 | 167 | 2,29,89 |
| 173 | 23,83 | 227 | 29,97 |
| 251 | 5,73 | 311 | 13,89 |
| 317 | 7,83 | 359 | 2,41 |
| 479 | 5,97 | 839 | 2,61 |
| 1223 | 2,73 | 1847 | 2,89 |
| 2207 | 2,97 | | |

Only 167 gives three neighbors. No outside prime touches two original isolates. The only bank pair with two distinct common outside contacts is {2,89}: contacts 167 and 1847. In particular the direct two-contact experiment sees nothing above 2207, regardless of what happens to the connected-component experiment.

## Reproduction
```python
from math import isqrt
from itertools import combinations

def prime(n): return n >= 2 and all(n % d for d in range(2,isqrt(n)+1))
P = [n for n in range(2,2208) if prime(n)]
B = P[:25]
def adj(x,y): return x != y and isqrt(x+y)**2 == x+y
def reach(p,L):
    seen, todo = {p}, [p]
    for x in todo:
        for y in L:
            if y not in seen and adj(x,y):
                seen.add(y)
                todo.append(y)
    return seen

I = [p for p in B if reach(p,B)=={p}]
assert I == [37,43,67]
assert len(reach(2,B))==22
for p,e,r in zip(I,[107,101,257],[107,223,257]):
    assert e == next(q for q in P[25:] if adj(p,q))
    assert not (reach(p,[q for q in P if q<r]) & (set(B)-{p}))
    assert reach(p,[q for q in P if q<=r]) & (set(B)-{p})
for (p,r),h in zip(combinations(I,2),[383,419,419]):
    assert r not in reach(p,[p,r]+[q for q in P if 97<q<h])
    assert r in reach(p,[p,r]+[q for q in P if 97<q<=h])
supports = {}
for p,r in combinations(B,2):
    for u in range(1,isqrt(r-p)+1):
        v, rem = divmod(r-p,u)
        if rem or u>=v or (v-u)%2: continue
        q = ((v-u)//2)**2-p
        if q>97 and prime(q): supports.setdefault(q,set()).update([p,r])
assert len(supports)==15 and max(supports)==2207 and max(map(len,supports.values()))==3
for q,ps in sorted(supports.items()): print(q,sorted(ps))
```

## What moves across topics
- The [Ogg relabeling hostile control](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session32_square_monster_20261023/PRIME_BLOCK_CARDINALITY_HOSTILE.md) rejects equality of cardinalities as a substitute for incidence; our relay table adds a finer failure even after keeping the correct prime labels.
- The [three-square palette experiment](https://github.com/eliottcassidy2000/math/blob/66780def4582dfc52720696f87bf0e7814668778/research/hardy_graceful_three_square_palette_20261213.md) also separates availability from attachment: the longest compulsory edge must join distinct forest components, not merely supply an unused difference.
- The [book-cap paid repair](https://github.com/eliottcassidy2000/math/blob/4bc940cf989e677dad6a0f71942af9b70dc98052/research/erdos600_degree_two_pair_contacts_except_sealed_quadrangles_20261213.md) likewise fails to reduce to neighbor counts; its two donors share a paid middle contact. This is a method comparison only. No prime-bank adjacency has been identified with a book-cap repair graph or a torsion operator.

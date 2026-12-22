# Seven ordinary divisibility probes give the 1440 apex

[Euclid's six local membership tests](./euclid-gilbreath-1440-six-local-bits-xor-apex.md) compute the apex on the fixed synthetic 1440 bank. A membership test can hide a disjunction. If a probe must instead be one ordinary question of the form “does p divide n+2h?”, for one of the seven named primes and a single offset, the exact worst-case cost is **seven probes**, even allowing adaptive queries, a nonlinear decoder and arbitrary integer offsets. No phase vector is supplied to the decoder; the successful-bank promise is still required. This is the ranked-observation distinction in [the observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): keep track of the physical probe underlying the compressed mark.

Use the [successful-bank replay](./gilbreath-1440-witness-152-states-six-phase-reads.md), with coordinates q_p satisfying p | n+2h exactly when h≡q_p (mod p). The XOR of the following ordinary divisibility reports gives the depth-14 apex divided by six. All h are actual optional sites of the source witness:

| p | h | h mod p |
|---:|---:|---:|
| 19 | 579 | 9 |
| 23 | 4041 | 16 |
| 29 | 2886 | 15 |
| 31 | 7506 | 4 |
| 41 | 576 | 2 |
| 43 | 1731 | 11 |
| 43 | 5199 | 39 |

Notice that this is **not** just a literal expansion of Euclid's predicates. Among successful tapes residue 5 mod 19 never occurs; the first new probe complements the old predicate on its realized support. Each other new local predicate also complements its old counterpart, so the six complements cancel in the XOR. This identity can be verified directly on all 152 successful tapes.

## Fixed lower bound

For each p make a graph on its menu residues: join two if some opposite-apex tapes agree at every other prime and differ between those two residues at p. A fixed panel of singleton tests at p must cover every edge (a yes at one endpoint is the only way to distinguish those two tapes). The nonempty graphs have these edges:
```
19: (6,9) (9,12)
23: (16,19)
29: (15,18)
31: (4,7)
41: (2,5)
43: (11,14) (36,39)
```
Thus the 43-shore needs two probes and each of the five other shores needs one. The minimum covers choose residue 9 at 19 and one endpoint of each of the remaining six edges, counting both edges at 43. This is only a necessary local condition; the displayed panel checks the full apex globally.

## Replay with the source definitions M, P, D

```python
from itertools import combinations
from functools import cache
F = [(q, 1^(w.bit_count() % 2)) for w,Q in enumerate(M) for q in Q]
Q = [(i,r) for i,d in enumerate(D) for r in d]
B = [sum(1<<j for j,(q,a) in enumerate(F) if q[i]==r) for i,r in Q]
A = sum(1<<j for j,(q,a) in enumerate(F) if a)
U = (1<<len(F))-1
chosen = [(19,9),(23,16),(29,15),(31,4),(41,2),(43,11),(43,39)]
idx = [Q.index((P.index(p),r)) for p,r in chosen]
assert all(sum((B[b]>>j)&1 for b in idx)%2 == a for j,(q,a) in enumerate(F))
E = [set() for _ in D]
for (q,a),(v,b) in combinations(F,2):
    dif = [i for i in range(len(D)) if q[i]!=v[i]]
    if a!=b and len(dif)==1:
        i, = dif
        E[i].add(tuple(sorted((q[i],v[i]))))
assert E == [set(), {(6,9),(9,12)}, {(16,19)}, {(15,18)},
             {(4,7)}, {(2,5)}, {(11,14),(36,39)}]
@cache
def opt(s):
    if not (s&A and s&(U^A)):
        return 0
    return min(1+max(opt(t),opt(s^t)) for b in B
               if (t := s&b) and t!=s)
assert opt(U)==7
assert opt.cache_info().currsize >= 17622
```

A nonmenu probe is identically false under the promise and cannot help. The unknown number n itself is not supplied as an unrestricted integer input: the decoder sees only the specified divisibility answers. A different prime outside the seven, an unpromised n, or a proof of prime adjacency is not covered.

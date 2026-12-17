# The five-bit toll bank jumps from 9 reads to 11 at prime 6,532,073

Extend [the six-read classification](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/research/gilbreath-five-bit-six-reads-through-five-million.md). Coordinates are zero-based (depth, column). There are exactly **12 minimum fixed banks** through 6,526,789, each of size **8**. At 6,526,799 the minimum is **9**, held through the prime immediately before 6,532,073, and at 6,532,073 the minimum jumps to **11**. There are exactly **12** optimal banks at that endpoint.

Write P for the five original singleton reads. Each 11-read optimum is P together with one choice from each of:
- A = {(3,152064), (4,152065)};
- B = {(7,209984), (8,209983), (11,209984)};
- C = {(1,218231), (0,218232)};

and all three cells D = {(31,224639), (31,224640), (31,224642)}. These are *all* size-11 optima. The three cells in D each have true value 32, so the five-bit toll reads them all as zero.

## Why the ninth-read clause collapses

The earlier report gives the first five singleton paths and A, and a score-two path at 6,086,809 with missing sites exactly B. For each of the six choices A×B the first residual failure is 6,362,141 with missing sites exactly C, so no bank can avoid C: the witness only needs one prior choice of A and B and avoids all other underpaid sites. The 12 resulting banks all certify through 6,526,789. Each fails at 6,526,799 with missing sites exactly E = {(31,224640), (30,224641), (15,224649)}. Any choice from E certifies the prefix before 6,532,073 (the first residual failure for each choice).

At 6,532,073, restore every cell in A∪B∪C∪D∪E except one specified element of D, plus P. A score-two path still exists, with only the specified element underpaid. Each of the three elements of D is therefore mandatory in *any* bank for that prefix, whether it uses this candidate menu or not. The first site in E is already in D, so the extra clause is absorbed rather than increasing the count to 12. The disjoint required sets P, A, B, C, and D give the lower bound 5+1+1+1+3=11. Replaying all 12 banks of that form proves sufficiency. This classifies the finite toll method, not Gilbreath's conjecture.

## Replay

Compile [the prior binary-tail checker](https://github.com/eliottcassidy2000/math/blob/40b3e212813d0974d1926a563197d4934d07600a/research/code/gilbreath-five-bit-binary-tail.c) with `cc -O3 gilbreath-five-bit-binary-tail.c -o toll`. This driver checks named endpoints, the sets of missing tolls and the surviving combinations.

```python
from itertools import product, chain
from subprocess import check_output

P = [(3,77276),(3,77275),(3,96682),(3,96683),(1,112703)]
A = [(3,152064),(4,152065)]
B = [(7,209984),(8,209983),(11,209984)]
C = [(1,218231),(0,218232)]
D = [(31,224639),(31,224640),(31,224642)]
E = [(31,224640),(30,224641),(15,224649)]
def run(n, bank):
    lines = check_output(["./toll",str(n),*map(str,chain.from_iterable(bank))],text=True).splitlines()
    return lines[0].split(), {tuple(map(int,s.split()[1:3])) for s in lines[1:]}
def fail(n, bank, p, missing):
    head, marks = run(n, bank)
    assert head[0:2] == ["FAIL",str(p)] and marks == set(missing), (head, marks)
for a in A:
    fail(6532073,P+[a],6086809,B)
for a,b in product(A,B):
    fail(6532073,P+[a,b],6362141,C)
for a,b,c in product(A,B,C):
    fail(6532073,P+[a,b,c],6526799,E)
    head,_ = run(6526798,P+[a,b,c])
    assert head[:3] == ["CERT","6526798","6526789"]
    for e in E:
        fail(6532073,P+[a,b,c,e],6532073,[D[0] if e==D[1] else D[1]])
    head,_ = run(6532073,P+[a,b,c]+D)
    assert head[:3] == ["CERT","6532073","6532073"]
for d in D:
    fail(6532073, P+sorted(set(A+B+C+D+E)-{d}), 6532073, [d])
```

# First-orbit period 960 is excluded by four compulsory orders

In [the smooth-period search](https://github.com/eliottcassidy2000/math/blob/bd02443f0f28c91b3991cf7bc2b47ee7408a8824/research/shannon-two-hit-pentagon-smooth-hall-pair-capacity-pruning.md), period 960 exactly saturates fresh-slot capacity. Here is a short phase certificate excluding it at 18 guards, with arbitrarily large primes. First orbit phases are (0,0,3,11,1) for seed orders (4,15,12,20,3).

There are 352 old holes. At least two additions have order divisible by 64 by the [same-parent last-digit argument](two-hit-pentagon-last-digit-saturation-smooth-period-prune.md). At least three additions have order divisible by 5 by the Hall bound for the sole 5-adic digit: five guards total, two in the seed. Thus split the order stock by (5 divides d,64 divides d). The unrestricted individual fresh maxima, with generous residual caps and ignoring candidates with zero fresh sites, are:
```
00: 72,40,36,20,20,18,10,10
10: 48,32,16,16,16,8,8,4,4,4,4,4,4,2,2,2,2,2,2
01: 9,9,5,5,5
11: six 2s and thirteen 1s
```
Get the caps from Phi_d(2) for d|960 as in the linked audit. The best sum with 13 labels is 352, and it occurs only with multiplicities (6,5,2,0) in the displayed order. The full selected order multiset is then 8,24,16,48,48,32 from the first row, 10,30,40,60,60 from the second, and 64,64 from the third. Smaller selections cannot attain the bound (padding with unused positive labels is possible in this relaxation). Each must attain its individual maximum and no two added classes may overlap on an old hole, or coverage would fall below 352.

Already the four orders 8,24,30,16 cannot do so. Their maximizing phases respectively are (1,2,5,6), (2,5,14,17), (5,17,23,29), and (1,2,5,6,9,10,13,14). Together with the seed, their common phase check has period 240. Among the first three there are exactly eight admissible triples: (r8,r24)=(2,14) or (6,2), times any of the four r30 values. In each case all eight order-16 choices fail. The test simply forbids total multiplicity above two and forbids any double addition at an old hole. It does not need to enforce old private witnesses jointly.

```python
from itertools import product
O = (4,15,12,20,3)
R = (0,0,3,11,1)
D = (8,24,30,16)
P = [(1,2,5,6),(2,5,14,17),(5,17,23,29),(1,2,5,6,9,10,13,14)]
def ok(rs):
    for x in range(240):
        seed = sum(x%d==r for d,r in zip(O,R))
        add = sum(x%d==r for d,r in zip(D,rs))
        if seed+add>2 or (not seed and add>1):
            return False
    return True
assert sum(ok(rs) for rs in product(*P[:3])) == 8
assert not any(ok(rs) for rs in product(*P))
```

Thus the first orbit at 960 is genuinely infeasible, rather than a survivor of the capacity test. No inference for all remaining periods or for the minimum coefficient.

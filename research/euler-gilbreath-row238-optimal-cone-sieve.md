# Row 238: exact local three-prime and full-cone fifteen-prime upgrades

Follow-up to the [eight-profile joint height fiber](euler-gilbreath-row238-two-height-pins-coarse-joint-fiber.md). Instead of acquiring any exact heights or checksum reports, add divisibility tests at the reachable site values. All results here are conditional on the existing coarse bands and the forced starting position 191901781. They do not rely on a new observation of actual prime sites.

## Two sibling pins

The three sites whose values vary independently have low/high alternatives 191904277/191904281, 191904367/191904371, and 191904409/191904413. The primes 29, 73, and 71 respectively reject the three wrong alternatives. Every surviving history has the actual local address (0,0,1), hence both heights equal 2. Whole-cone histories drop from 442368 to 18432. Three distinct extra primes are necessary: flipping any one of the three bits changes the actual height bit, and the three wrong sites have disjoint prime-divisor sets:
```
191904281: 29,67,283,349
191904371: 73,2628827
191904409: 71,2702879
```

## Whole 239-gap tape

Exactly fifteen added primes force the whole tape, with smallest possible maximum prime 2131. There are fifteen endpoint-preserving one-site alternatives to the actual tape, listed by the following replay; the prime-divisor sets of all fifteen are pairwise disjoint. Any sieve recovering the entire tape must hit each. A sixteenth one-site alternative shares prime 73 with the middle mark, so it is unnecessary for the lower bound. The one-site alternative 191902943 has least prime factor 2131. The displayed bank attains both optima.

```python
from math import isqrt
A=[33,6,9,5,10,11,9,6,6,3,1,5,12,7,5,6,4,11,9,15,1,20,4,6,6,6,3,9,11,12,3,7,20,7,18,20,15,27,1,6,3,12,3,3,2,10,12,5,3,6,27,22,6,5,16,6,8,15,16,21,3,17,10,17,6,15,1,3,2,6,22,5,12,9,4,8,10,9,6,14,3,7,5,9,9,1,11,4,5,9,1,11,1,14,9,15,1,21,9,8,13,29,1,15,2,18,9,4,2,4,18,11,7,3,11,1,8,4,23,13,6,8,21,6,1,9,11,10,9,9,11,3,40,5,6,15,15,4,6,17,4,11,15,4,3,2,10,9,9,15,8,10,9,21,8,6,16,8,1,5,1,9,6,17,16,29,13,9,5,10,6,8,9,10,5,7,9,9,2,9,9,10,8,4,11,15,25,9,20,4,11,3,7,6,3,15,6,3,6,6,23,16,5,6,3,6,6,13,5,12,19,2,9,16,2,6,1,3,15,8,22,5,18,3,21,1,5,25,3,2,22,2,21,13,14,13,5,3,7]
B=[31,4,7,3,8,11,7,4,4,3,1,3,12,7,3,4,4,11,7,15,1,20,4,4,4,4,3,7,11,12,3,7,20,7,16,20,15,27,1,4,3,12,3,3,2,8,12,3,3,4,27,20,4,3,16,4,8,15,16,19,3,15,8,15,4,15,1,3,2,4,20,3,12,7,4,8,8,7,4,12,3,7,3,7,7,1,11,4,3,7,1,11,1,12,7,15,1,19,7,8,11,27,1,15,2,16,7,4,2,4,16,11,7,3,11,1,8,4,23,11,4,8,19,4,1,7,11,8,7,7,11,3,40,3,4,15,15,4,4,15,4,11,15,4,3,2,8,7,7,15,8,8,7,19,8,4,16,8,1,3,1,7,4,15,16,27,11,7,3,8,4,8,7,8,3,7,7,7,2,7,7,8,8,4,11,15,23,7,20,4,11,3,7,4,3,15,4,3,4,4,23,16,3,4,3,4,4,11,3,12,19,2,7,16,2,4,1,3,15,8,20,3,16,3,19,1,3,23,3,2,20,2,19,11,12,11,3,3,7]
C=[33,6,9,5,10,13,9,6,6,5,1,5,14,9,5,6,6,13,9,17,1,22,6,6,6,6,5,9,13,14,5,9,22,9,18,22,17,29,1,6,5,14,5,5,2,10,14,5,5,6,29,22,6,5,18,6,10,17,18,21,5,17,10,17,6,17,1,5,2,6,22,5,14,9,6,10,10,9,6,14,5,9,5,9,9,1,13,6,5,9,1,13,1,14,9,17,1,21,9,10,13,29,1,17,2,18,9,6,2,6,18,13,9,5,13,1,10,6,25,13,6,10,21,6,1,9,13,10,9,9,13,5,42,5,6,17,17,6,6,17,6,13,17,6,5,2,10,9,9,17,10,10,9,21,10,6,18,10,1,5,1,9,6,17,18,29,13,9,5,10,6,10,9,10,5,9,9,9,2,9,9,10,10,6,13,17,25,9,22,6,13,5,9,6,5,17,6,5,6,6,25,18,5,6,5,6,6,13,5,14,21,2,9,18,2,6,1,5,17,10,22,5,18,5,21,1,5,25,5,2,22,2,21,13,14,13,5,5,9]
base={3,5,7,11,13,61,809,5897}
P=[191901781]
for q in A: P.append(P[-1]+2*q)
def replay(add):
    state={P[0]:1}
    for b,c in zip(B,C):
        nex={}
        for x,k in state.items():
            for d in {b,c}:
                y=x+2*d
                if all(y%p for p in base|set(add)):
                    nex[y]=nex.get(y,0)+k
        state=nex
    return state
bank={17,131,191,19,2131,439,29,73,71,1429,331,107,1447,23,409}
assert replay([])=={P[-1]:442368}
assert replay([29,71,73])=={P[-1]:18432}
assert replay(bank)=={P[-1]:1}
def factors(n):
    out=set()
    for d in range(2,isqrt(n)+1):
        if d*d>n: break
        while n%d==0: out.add(d);n//=d
    if n>1: out.add(n)
    return out
seen=set()
for j in (9,14,19,27,61,72,133,138,140,156,165,196,198,202,209):
    x,=set(P[j-1]+2*g for g in {B[j-1],C[j-1]})-{P[j]}
    assert (P[j+1]-x)//2 in {B[j],C[j]}
    fs=factors(x)
    assert fs.isdisjoint(seen|base)
    seen|=fs
    print(j,x,sorted(fs))
assert 191902943 in [P[60]+2*g for g in (B[60],C[60])]
assert min(factors(191902943))==2131
```

Each one-site splice leaves all other site values unchanged, so any prime test removing that splice but keeping the actual tape must divide the named alternative. The dynamical replay handles longer splices as well; the one-site count alone is only a lower bound. This certifies a finite tape from already indexed bands, not the infinite conjecture.

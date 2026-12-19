# Three actual prime labels under one wrong direction sign

All three words in [Euler's named width-seven fiber](https://github.com/eliottcassidy2000/math/blob/6c7f941829b7a779e3d7cb7649ed8257f1080740/research/gilbreath-width-seven-one-wrong-sign-three-labels.md) occur as consecutive-prime half-gap windows. The table lists first starts found by an exhaustive ordered wheel through 19 and exact trial division.

| Half-gaps | First start | First positive hot depth | Two left second bits |
|---|---:|---:|---|
| 2,1,5,4,3,2,1 | 54,115,483 | 2 | 01 |
| 4,3,5,4,3,2,3 | 1,155,929 | never | 00 |
| 6,3,5,4,3,2,1 | 21,957,961 | 1 | 10 |

These three windows prove that the trusted parities and span trit, together with one potentially wrong direction sign, can require at least two fresh binary reads even on actual primes. No conclusion is made about the prime-2 wall or about other fibers.

## Exact fresh-fault costs in this named three-word subfiber

Index the words A,B,C in table order. Ignoring constant bits and complementing a read if needed, each second-bit read isolates exactly one of these three labels. Direct iteration of the difference array gives respectively **9,2,1** available cells of those types. The A types, in zero-based (depth,column) coordinates, are (0,1),(1,1),(2,0),(2,1),(3,1),(4,0),(4,1),(5,1),(6,0). The B types are (0,0),(0,6); the C type is (1,0).

| Additional faults in fresh bits | Fixed bank | Adaptive reads |
|---|---:|---:|
| none | 2 | 2 |
| one erasure | 3 | 3 |
| two erasures | 5 | 4 |
| one wrong bit | 5 | 5 |

For a fixed bank, two labels differ exactly on the reads assigned to either label. Each of the three pair sums must therefore reach distance 2t+e+1. Distances one and two require respectively two and three reads; distance three requires at least five by summing the three inequalities, and (2,2,1) attains it. The full B/C distance is three, so stronger budgets with 2t+e>=3 are impossible even adaptively: on that pair, erase e differing reads where possible and split the remaining at most 2t differing replies between the two explanations.

With two erasures, read B first. If erased, one read of each type (using the remaining B cell) corrects the remaining erasure. If it isolates B, stop; if it eliminates B, three A cells distinguish A from C despite two erasures. Erasing the first two queries makes a three-read strategy impossible, since one bit cannot distinguish three labels. The one-erasure lower bound follows in the same way. With one extra wrong bit, the first answer that agrees with two candidates leaves them each with a full lie and the third with no lie. At a proposed total of four queries, the remaining three binary slots must represent at least 4+4+1=9 distinct answer strings, exceeding eight. A strategy that stops early can be padded by dummy binary questions to apply this count. Thus feedback saves exactly one at two erasures, but none with one wrong fresh bit.

## Prime certificates and ordered replay

- Start 54115483. Marked primes: 54115483, 54115487, 54115489, 54115499, 54115507, 54115513, 54115517, 54115519. Odd omitted offsets:proper divisors: 2:3, 8:3, 10:467, 12:5, 14:3, 18:11, 20:3, 22:5, 26:3, 28:163, 32:3.
- Start 1155929. Marked primes: 1155929, 1155937, 1155943, 1155953, 1155961, 1155967, 1155971, 1155977. Odd omitted offsets:proper divisors: 2:7, 4:3, 6:5, 10:3, 12:19, 16:3, 18:13, 20:17, 22:3, 26:5, 28:3, 30:7, 34:3, 36:5, 40:3, 44:7, 46:3.
- Start 21957961. Marked primes: 21957961, 21957973, 21957979, 21957989, 21957997, 21958003, 21958007, 21958009. Odd omitted offsets:proper divisors: 2:3, 4:5, 6:151, 8:3, 10:7, 14:3, 16:19, 20:3, 22:37, 24:5, 26:3, 30:11, 32:3, 34:5, 38:3, 40:13, 44:3.

```python
from math import isqrt,prod
from itertools import accumulate
Q=(2,3,5,7,11,13,17,19)
M=prod(Q)
ok=bytearray([1])*M
for p in Q: ok[::p]=bytes(M//p)
units=[x for x in range(1,M,2) if ok[x]]
def prime(x):
    return x==2 or (x>2 and x%2 and all(x%j for j in range(3,isqrt(x)+1,2)))
def first(w,N=10**9):
    O=(0,*accumulate(2*d for d in w))
    J=set(range(2,O[-1],2))-set(O)
    def match(s): return all(prime(s+t) for t in O) and not any(prime(s+t) for t in J)
    for s in range(3,20,2):
        if match(s): return s
    R=[r for r in units if all(ok[(r+t)%M] for t in O)]
    for b in range(0,N+1,M):
        for r in R:
            s=b+r
            if 19<s<=N-O[-1] and match(s): return s
for w in [(2,1,5,4,3,2,1),(4,3,5,4,3,2,3),(6,3,5,4,3,2,1)]:
    print(first(w))
```

# Same prime-rank phase and a 30,030-wheel after one transfer

[Hadamard's one-transfer alias](https://github.com/eliottcassidy2000/math/blob/9eb047407ad4a5ceca3af96c60ad285118973fd0/research/hadamard-gilbreath-actual-prime-one-transfer-matched-apertures.md) works with the same two gap shapes even after raising the starting wheel from 30 to **30,030**. The actual pair is:

| start | consecutive prime window including append | one-based start rank |
| --- | --- | --- |
| 13,580,713 | 13580713, 13580731, 13580737, 13580747, 13580753 | 884527 |
| 757,903 | 757903, 757909, 757927, 757937, 757943 | 60815 |

Both starts are 7153 mod 30030 and both ranks are 15 mod 16. All invariants determined by the two offset shapes are unchanged from Hadamard's comparison: the drivers are (5,2,4) and (5,4,2), the next half-gap is 3, and their folds are 4 and 0. The entire pre-append gap histogram agrees, and every corresponding prime agrees mod 6. The larger wheel holds the **starting** residue fixed, not the interior location where the shapes differ. [Hadamard's scaled construction](https://github.com/eliottcassidy2000/math/blob/f93c39f5970f5a122187131fa42564e29d4c1922/research/hadamard-gilbreath-one-transfer-beats-every-fixed-wheel.md) makes all positions match modulo a prescribed modulus by varying the shapes; the argument below instead keeps the two original shapes fixed.

## Why every finite starting wheel passes the local sieve

Take the desired offsets A={0,18,24,34,40} and B={0,6,24,34,40}; their union U has six elements. Its residue counts mod 2,3,5 are 1,2,4 and any prime greater than six sees fewer residue classes than its modulus. Thus U is admissible. For any finite modulus M the exact number of start residues passing both prime-side tests is
```
∏_{p^e || M} p^(e−1)(p−|U mod p|).
```
For M=30030 this is 84 (the counts at 7,11,13 are 5,5,6). That is a sieve count, not an occurrence count.

Fix any passing residue r mod M. For either shape separately assign each undesired integer offset h in [0,40] its own distinct prime p_h>40 not dividing M. Force the start to be −h mod p_h, while retaining r mod M. CRT gives one progression. All its desired offsets are coprime to the progression modulus: at p_h their differences from h are nonzero and have absolute value ≤40, and the old modulus was passed by construction. Outside the modulus the same desired shape is admissible because the progression multiplier is invertible. Therefore **conditional on Dickson's prime-tuples conjecture**, both shapes occur infinitely often as actual consecutive windows in the same chosen start residue, for every fixed M. The two progressions are different. This does not force the same rank class at arbitrary M, nor allow both shapes to be consecutive at the same absolute start. For the latter, having both changed labels prime would itself veto consecutiveness.

[Riemann's fixed-gap veto](https://github.com/eliottcassidy2000/abstract-structures/blob/d81e16593daa7b77c232bc6356afded75c1b5198/abstract-concepts/gilbreath-right-driver-last-gap-fixed-wheel-veto.md) and [Euclid's actual-prime examples](https://github.com/eliottcassidy2000/abstract-structures/blob/0f81c04fcb2a4ef49ba446ae076bfacfe2ac43f4/abstract-concepts/gilbreath-real-prime-positive-driver-transfer.md) distinguish a uniformly inadmissible edit from one needing the anchored interior lift. The atlas's [rootless wheel colors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md) makes the same distinction between local sieve survival and adjacency.

## Reproducible finite check

The census to 25,000,000 has 140 consecutive occurrences of A and 222 of B. Under the same rank-mod-16 key it finds no pair matching start modulo 510510 in that finite range. No assertion is made beyond it. This Python replay reproduces the census and checks the reported pair.

```python
from math import isqrt
from bisect import bisect_left
N = 25_000_000
s = bytearray(b'\x01')*(N+1)
s[:2]=b'\x00\x00'
for p in range(2,isqrt(N)+1):
    if s[p]:
        s[p*p::p]=bytes((N-p*p)//p+1)
P=[i for i,v in enumerate(s) if v]
A=(0,18,24,34,40)
B=(0,6,24,34,40)
starts=(13_580_713,757_903)
for n,F,k in zip(starts,(A,B),(884527,60815)):
    i=bisect_left(P,n)
    assert P[i:i+5]==[n+d for d in F] and i+1==k
assert starts[0]%30030==starts[1]%30030==7153
assert 884527%16==60815%16==15
counts=[0,0]
keys=[set(),set()]
for i in range(len(P)-4):
    x,y,z,t,u=P[i:i+5]
    if u-x!=40 or z-x!=24 or t-x!=34: continue
    if y-x not in (18,6): continue
    k=int(y-x==6)
    counts[k]+=1
    keys[k].add((x%510510,(i+1)%16))
assert counts==[140,222] and not keys[0]&keys[1]
```

Archive draws: [November's primorial-wheel CRT replay](https://github.com/eliottcassidy2000/math/commit/3df110fdc6569fb4563a26582dac66eb4bc328cb) suggests constructive compulsion of composites rather than just testing desired slots. [July's residue-gap reduction](https://github.com/eliottcassidy2000/math/commit/3857e0fc4e1c2433b3d66c3b41609b71ad71a1b9) suggests isolating the single changed interior site. [June's patch-completeness audit](https://github.com/eliottcassidy2000/math/commit/38391b648e7652d1e573c03ed39c471a38a39fa0) suggests testing both full shapes on the **same** local residue key, not comparing marginal counts.

No claim about the prime-2 wall follows from these local windows.

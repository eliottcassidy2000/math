# Complete prime-wheel census for the cap-ten pentagon

The [pentagon criterion](hadamard-gilbreath-cap-eight-gate-and-cap-ten-pentagon.md) characterizes height 3 at depth≥2: the half-gaps walk along the five-cycle 1–2–3–4–5–1, and the Pascal bit marking visits to the closing edge is one. [Riemann's 3–5–7–11 sieve](riemann-gilbreath-real-prime-caps-eight-ten.md) gives 41 gaps; the complete wheel lowers this to **31 gaps**, which is sharp for wheel admissibility, not currently for actual consecutive primes.

Enumerate the nonempty five-cycle words starting at each unit residue mod 2310, discarding any extension whose cumulative offset leaves the wheel. Only finitely many words can occur: a gap in the wheel exceeds 10 and recurs every 2310, so the recursion cannot wrap indefinitely. Deduplicate by the literal gap word. For each word, let O be the cumulative offsets including 0. For any prime ℓ, a start class survives iff O mod ℓ does not fill the field. Since |O|≤42 from the initial enumeration, only primes at most 41 need testing; independent surviving local classes then give a common start by CRT. The extra filters 13,17,19 do all of the work: every other prime leaves all surviving words admissible. No number theoretic assumption beyond this elementary wheel computation is used.

Exact counts: 58696 distinct nonempty words initially, 24678 clear all primes. The first blocker is 13 for 27524 words, 17 for 5492, and 19 for 1002. The maximum admissible word length and the maximum length with an odd closing-edge Pascal reading are both 31. There are 2 maximally long height-3 candidates, the following word and its reversal:
```
4,2,10,8,10,8,10,8,10,2,10,2,10,8,10,2,10,2,10,8,6,4,2,4,6,8,10,8,10,8,6
```

It follows that any actual prime window starting above 19, of gaps all at most 10 and with ≥32 gaps, has half-gap apex at most 2. This uses the exactly tested 13–17–19 extension to exclude a height-3 cone. It says neither that the 31-gap word occurs on consecutive primes nor that height 2 is impossible.

Trial-sieve data below 12 million: the longest actual height-3 window observed has 11 gaps, with primes 21557, 21559, 21563, 21569, 21577, 21587, 21589, 21599, 21601, 21611, 21613, 21617. This computation is only a finite check. The code to reproduce the wheel and the witness follows.

```python
from math import gcd
from itertools import accumulate

M = 2310
unit = [gcd(x, M) == 1 for x in range(M)]
words = set()
def walk(end, last, word):
    words.add(word)
    for h in (1+(last-2)%5, 1+last%5):
        e = (end+2*h)%M
        if unit[e]:
            walk(e,h,word+(2*h,))

for r in range(M):
    if unit[r]:
        for h in range(1,6):
            if unit[(r+2*h)%M]:
                walk((r+2*h)%M,h,(2*h,))

survivors, hot, blocks = [], [], {}
for w in words:
    offsets = (0,*accumulate(w))
    blocker = next((p for p in (13,17,19,23,29,31,37,41)
                    if len({o%p for o in offsets}) == p),None)
    if blocker is not None:
        blocks[blocker] = blocks.get(blocker,0)+1
        continue
    survivors.append(w)
    t = len(w)-2
    if t >= 0 and sum(abs(w[j+1]-w[j]) == 8 for j in range(t+1) if j&t == j)%2:
        hot.append(w)
assert len(words)==58696 and len(survivors)==24678
assert blocks=={13:27524,17:5492,19:1002}
assert max(map(len,survivors))==max(map(len,hot))==31
assert sum(len(w)==31 for w in hot)==2

primes = [21557,21559,21563,21569,21577,21587,21589,21599,21601,21611,21613,21617]
from math import isqrt
prime = lambda n: n >= 2 and all(n%d for d in range(2,isqrt(n)+1))
assert [n for n in range(primes[0],primes[-1]+1) if prime(n)]==primes
a = [(v-u)//2 for u,v in zip(primes,primes[1:])]
while len(a)>1:
    a=[abs(v-u) for u,v in zip(a,a[1:])]
assert a==[3]
```

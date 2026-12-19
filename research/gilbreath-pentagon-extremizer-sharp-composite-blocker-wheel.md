# The 31-gap pentagon needs blocker prime 47 for a complete adjacency fence

[Hadamard's complete cap-ten census](https://github.com/eliottcassidy2000/math/blob/0208ad50dc1a2bf8d4bfaae670a0a10132903cc5/research/hadamard-gilbreath-cap-ten-complete-wheel-pentagon-census.md) gives one admissible hot 31-gap word and its reversal. Endpoint admissibility is only half the problem. The opposite optimization is to choose congruences that protect its 32 named offsets *and cover every omitted site*. For this word, the least achievable largest blocker prime is **47**, with six minimum-size solutions at that cutoff.

Let O be the 32 cumulative offsets of the word, starting at 0 and ending at 216. A blocker (p,r) prescribes start n≡−r mod p; it protects the word if r∉O mod p and covers the holes ≡r mod p. At each prime one can use only one residue. Prime 2 forces n odd, disposing of all odd offsets. At primes 3,5,7,11,13,17,19 there is exactly one permitted r at each: 2,3,1,10,12,11,9 respectively. Since they are forced whenever included and cannot harm a coverage test, include them all when optimizing the cutoff. Their union leaves precisely
[
30,40,46,100,132,172,196,214.
]

On this eight-hole panel a separate bitmask update by each prime gives the following exact counts:

| largest prime tested | reachable masks | most holes covered |
| --- | ---: | ---: |
| 23 | 3 | 2 |
| 29 | 11 | 3 |
| 31 | 45 | 4 |
| 37 | 108 | 5 |
| 41 | 212 | 6 |
| 43 | 247 | 7 |
| 47 | 256 | 8 |

For each new prime, from every old mask allow staying at the same mask or adjoining the subset covered by one permitted residue; transitions use only the **old** mask bank. Keeping the least number of nonempty new residues and the number of ways to achieve it gives six additional blockers and six optimal choices. This is minimal *additional* support after the forced prefix has been installed, not a claim about minimal total support with arbitrary larger primes. A representative additional list is
[
(23,7),(29,22),(31,7),(41,8),(43,3),(47,40).
]
The reversal has identical counts, since replacing offsets by 216−offset transports every residue and every hole. A direct replay for the mask counts is:

```python
from itertools import accumulate
w = [4,2,10,8,10,8,10,8,10,2,10,2,10,8,10,2,10,2,10,8,6,4,2,4,6,8,10,8,10,8,6]
O = {0, *accumulate(w)}
R = sorted(set(range(0,217,2))-O)
for p in [3,5,7,11,13,17,19]:
    a = set(range(p)) - {o%p for o in O}
    assert len(a)==1
    r = next(iter(a))
    R = [h for h in R if h%p!=r]
assert R == [30,40,46,100,132,172,196,214]
dp = {0:(0,1)}
for p in [23,29,31,37,41,43,47]:
    bank = dict(dp)
    for r in set(range(p)) - {o%p for o in O}:
        b = sum(1<<i for i,h in enumerate(R) if h%p==r)
        for m,(cost,count) in dp.items():
            n = m|b
            if n==m: continue
            old,ways = bank.get(n,(999,0))
            if cost+1<old: bank[n] = (cost+1,count)
            elif cost+1==old: bank[n] = (old,ways+count)
    dp = bank
    print(p,len(dp),max(m.bit_count() for m in dp))
assert dp[255] == (6,6)
```

The displayed list gives the explicit progression
[
n=8070369342940477+16618642772661930,u.
]
Every undesignated site between n and n+216 has a fixed divisor at most 47, and no designated site is divided by any used prime. The 32 affine forms at designated sites are admissible: inside the progression modulus they are units, and outside it admissibility follows exactly from the complete pentagon wheel. There is no claim that these actual 32 primes have been found.

**Conditional consequence.** Dickson's conjecture for this single fixed admissible 32-form family would give infinitely many actual consecutive-prime hot windows of length 31. More generally, under Hardy–Littlewood for the 32 original offsets and each augmentation by one intervening site, the number of occurrences as consecutive primes with starts ≤X is asymptotic to the 32-tuple singular series times X/log(X)^32. Indeed an admissible augmentation contributes O(X/log(X)^33), and a nonadmissible augmentation has only finitely many possible starts. The fixed composite blockers above instead reduce the existence claim to just the one named family. Thus improving the unconditional cap-ten bound beyond 31 would require ruling out an explicit admissible family, in conflict with that instance of Dickson. This is a local extremizer, not evidence of a failed prime-2 wall.

The distinction between the five-cycle height rule, the endpoint wheel, and the hole blocker is the same marked distinction as in [the six-form dyadic sandwich sieve](./zeckendorf-dyadic-sandwich-growing-wheel-chamber-sieve.md) and [the one-address signed wheel rescue](./gilbreath-one-missing-fold-address-wheel-rescue.md). It is not captured by a single orientation or by a test of the endpoints alone.

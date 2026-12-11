# Erdős #11: the exact Wieferich core and a 24-new-prime requirement

December 11, 2026. This addresses the finite exponent-cover approach, not individual failures of the squarefree-plus-power-of-two conjecture. The [Granville–Soundararajan paper](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf) sets up covers with one chosen residue class per distinct odd prime, modulo (d_p=\operatorname{ord}_{p^2}(2)). The [preceding Fermat-bank calculation](https://github.com/eliottcassidy2000/math/commit/059fc45144e184db1e50c78f929d0bd4740ed64a) by Weil treated the special case in which the orders at the primes are powers of two. Here all orders are allowed. See also the [earlier density note](https://github.com/eliottcassidy2000/math/commit/29a613123f05cec686171c8a4e6fa9c4de1695be) for the relation to Sun–Zhao and to the conjecture about almost all odd integers.


**Subsequent seminar results.** The 24-prime count below is an elementary baseline, superseded by [Heraclitus's 372-prime certificate](https://github.com/eliottcassidy2000/math/commit/701b619248335a5da9dd4e809278a431afde1d75). The [Erdős lane's separate density bound](https://github.com/eliottcassidy2000/math/commit/e49ae8b0ca30345438d2957b7201648edc914f27) applies to actual exceptions. The pruning equivalence and exact six-row census below remain applicable.

## Exact pruning

Set (h_p=\operatorname{ord}_{p}(2)), which divides (p-1). Either (p) is Wieferich and (d_p=h_p), or (d_p=p h_p).

For any finite bank of primes, put its Wieferich primes into the core. Repeatedly retain any bank prime (q) that is non-Wieferich and divides (h_p) for a prime (p) already retained. This construction terminates; the arrows (p\to q) strictly decrease. Then, for **every** choice of residues, the full bank covers the integers if and only if its core does. More precisely, every surviving exponent class modulo the core period has a lift surviving the entire bank.

To prove this, remove omitted primes in decreasing order. When a non-Wieferich (p) is removed, no remaining modulus other than its own involves (p). An omitted ordinary (q<p) has only prime factors at most (q) in (d_q), while a retained modulus cannot involve (p) by the closure rule. In the remaining board, hold all other coordinates fixed. Exactly one or zero of the (p) lifts can be forbidden by (p)'s row, so a surviving point can always be lifted. Reversing the deletions proves the result. This is an equivalence about full coverage, not equality of the covered densities.

## Exact six-prime board

If the only Wieferich primes in a bank are drawn from (1093,3511), the core is contained in ({3,5,7,13,1093,3511}). Indeed (h_{1093}=364=4\cdot7\cdot13) and (h_{3511}=1755=3^3\cdot5\cdot13), and the ordinary orders in that set do not require further odd primes. The six moduli are (6,20,21,156,364,1755), with common period (49140).

The classes modulo 20 and 21 must overlap with density (1/420), since the moduli are coprime. This gives the upper bound (\sum 1/d_p-1/420=13348/49140). Residues ((0,1,1,39,55,2)) in the listed order attain it: every other pair is disjoint by its gcd test. So the optimal coverage of this core is precisely (13348/49140), about 27.16%.

## Uniform counting price of new Wieferich primes

Even if we keep *all* ordinary primes and allow both known Wieferich rows, these together cover less than (0.419) of the exponents, uniformly over every finite bank and all choices of residues. Keep the sharp six-row bound above. For the remaining odd primes below (2^{20}) the integer replay below bounds their total additional weight by (46637867960/10^{12}). No other Wieferich prime lies in this range, as the same replay verifies.

For the ordinary primes in (2^k<p\le2^{k+1}), (k\ge20), their product divides ({2^{k+1}\choose 2^k}), which is smaller than (2^{2^{k+1}}). The number of such primes is at most (2^{k+1}/k). Also (p\mid 2^{h_p}-1) implies (h_p\ge k+1), so their total weight is at most (2/(k(k+1))). Summing gives (1/10) for the entire ordinary tail. Adding the three bounds gives less than 0.419. No prime number theorem or assumptions on unknown Wieferich primes are used.

Every additional Wieferich prime has (p>2^{20}), so (p^2\mid 2^{d_p}-1) forces (d_p\ge41). Twenty-three such primes add at most (23/41), still below what is needed to cover. **A finite exponent cover therefore needs at least 24 distinct Wieferich primes outside (1093,3511)**. The reduction above also says exactly which ordinary rows can ever turn the remaining holes into a cover. Neither result rules out sporadic counterexamples with no full exponent cover.

### Integer replay

```python
from fractions import Fraction
from math import gcd, lcm

N, S = 2**20, 10**12
core = [3, 5, 7, 13, 1093, 3511]
mods = [6, 20, 21, 156, 364, 1755]
res = [0, 1, 1, 39, 55, 2]
assert [(j,i) for i in range(6) for j in range(i)
        if (res[i]-res[j]) % gcd(mods[i],mods[j]) == 0] == [(1,2)]
assert lcm(*mods) == 49140
C = sum((Fraction(1,m) for m in mods), Fraction(0)) - Fraction(1,420)
assert C == Fraction(13348,49140)

def order(p):
    d, q, t = p-1, p-1, 2
    while t*t <= q:
        if q % t == 0:
            while q % t == 0:
                q //= t
            while d % t == 0 and pow(2,d//t,p) == 1:
                d //= t
        t += 1
    if q > 1:
        while d % q == 0 and pow(2,d//q,p) == 1:
            d //= q
    return d

composite = bytearray(N)
W, subtotal = [], 0
computed = []
for p in range(2,N):
    if composite[p]:
        continue
    for j in range(p*p, N, p):
        composite[j] = 1
    if p == 2:
        continue
    w = pow(2,p-1,p*p) == 1
    if w:
        W.append(p)
    h = order(p)
    if p in core:
        computed.append(h if w else p*h)
    else:
        d = p*h
        subtotal += (S+d-1)//d
assert W == [1093,3511]
assert computed == mods
assert subtotal == 46637867960
bound = C + Fraction(subtotal,S) + Fraction(1,10)
assert bound < Fraction(419,1000)
assert bound + Fraction(23,41) < 1
```

# Erdős #11: at least 230 new Wieferich primes for a finite exponent cover

2026-12-11. A finite exponent cover requires at least **230 distinct base-two Wieferich primes other than 1093 and 3511**. This concerns the one-row-per-prime covering construction of [Granville–Soundararajan](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf), not isolated counterexamples. It builds on [Shannon's six-row core](shannon_erdos11_wieferich_cover_core_20261211.md) and the [seminar's order-split refinement](slack_seminar_erdos11_69_wieferich_rows_20261211.md). The only large external computation used is the published [Dorais–Klyve search](https://cs.uwaterloo.ca/journals/JIS/VOL14/Klyve/klyve3.html) up to P = 6,700,000,000,000,000. The second computation, below, uses only cyclotomic integers up to 650 bits and an integer branch certificate.

## Baseline and order capacities

An odd prime p forbids one residue class modulo its order at p²: this is p h at ordinary primes, h at Wieferich primes, with h the order at p. The density C of the six-row core is at most C0 = 13348/49140. Shannon's integer replay bounds other ordinary primes below 2^20 by 46637867960/10^12.

For 2^k < p ≤ 2^(k+1), use H = 2^floor(k/2). At each order h≤H the number of these primes is at most h/k, since their product divides 2^h−1. This part of the ordinary coverage is at most H/(k 2^k). For h>H use the bound 2^(k+1)/k on the number of primes in the bin, from the central binomial coefficient; this part costs at most 2/(kH). For k=2j and k=2j+1 together these are bounded by (3/(2j)+(5/2)/(2j+1))/2^j. Sum for 10≤j<20 and bound the rest using 11/80 times the geometric series. The total is below 484948507/10^12.

Now fix h≤650. Every new Wieferich prime with order h satisfies p≥P and p² divides Φ_h(2): none of the proper-divisor factors of 2^h−1 can contain p. Strip all prime factors ≤65536 from Φ_h(2), leaving R. If there are a new primes at this order, R≥P^(2a). Also, if R<(65537)P^(2a) and R is nonsquare, there cannot be a such primes. Indeed, dividing out their squared product would leave an integer at least 65537, since it is nonsquare and has no prime factor ≤65536. These tests bound the number of slots for h. Slots at higher orders can each have weight at most 1/651.

## CRT discounts and certificate

Write M=49140 for the core period. A row of order h coprime to M meets the complement of the core with density (1−C)/h. Thus in the covering budget it gets effective weight (1−C0)/h, while other new rows get weight 1/h. To justify replacing C by C0, write the bound before replacement as C+(1−C)A plus other contributions, with A the union density of the coprime-to-M rows. The expression is increasing in C since A≤1. Any subset of these rows with distinct prime orders is mutually independent by CRT; subtract from their summed weights (1−C0) times the difference between the sum of reciprocal orders and their union density.

Sort the slots by effective weight. For an order with several slots, take them initial-segment style, so testing whether its first slot is occupied is a test for presence of the order. Branch on the first 48 distinct prime orders in the weight ordering. At any node, previously absent first slots are deleted; all later slots of that order may be left in the budget as harmless overcounting. The best remaining 229 weights are an upper bound (so fewer than 229 need no separate case). A positively tested order contributes to the CRT discount once only. All branches prune strictly below one.

### Integer replay

The ordinary small-prime subtotal is independently replayable in the linked six-row note. The following checks the remainder. All intermediate rounding is toward a weaker bound.

```python
from fractions import Fraction as F
from math import gcd, isqrt

P, B, N, S = 6_700_000_000_000_000, 65536, 650, 10**12
c, M, m = 13348, 49140, 229
ceil = lambda a, b: (a+b-1)//b
tail = sum((F(3,2*j)+F(5,2*(2*j+1)))/2**j
           for j in range(10,20)) + F(11,80*2**19)
assert tail < F(484948507,S)
base = ceil(S*c,M) + 46637867960 + 484948507

sieve = bytearray(B+1)
primes = []
for p in range(2,B+1):
    if not sieve[p]:
        primes.append(p)
        for q in range(p*p,B+1,p):
            sieve[q] = 1
prime_set = set(primes)

phi = [0]*(N+1)
slots = []
for h in range(1,N+1):
    v = (1<<h)-1
    for d in range(1,h):
        if h%d == 0:
            v, rem = divmod(v,phi[d])
            assert rem == 0
    phi[h] = v
    if v < P*P:
        continue
    for q in primes:
        while v%q == 0:
            v //= q
    a, qpow = 0, 1
    while v >= qpow*P*P:
        qpow *= P*P
        a += 1
    if a and v < qpow*(B+1) and isqrt(v)**2 != v:
        a -= 1
    numerator = M-c if gcd(h,M)==1 else M
    slots.extend([(h,numerator)]*a)

slots.sort(key=lambda t:F(t[1],t[0]),reverse=True)
weights = [ceil(S*n,M*h) for h,n in slots]
prefix = [0]
for weight in weights:
    prefix.append(prefix[-1]+weight)
first, seen = [], set()
for i,(h,n) in enumerate(slots):
    if h in prime_set and h not in seen:
        assert gcd(h,M)==1
        seen.add(h)
        first.append((h,i))
        if len(first)==48:
            break

# At most 48 deletions, so omitted orders cannot enter the best 229.
h,n = slots[m+48]
assert F(n,M*h) > F(1,N+1)
missing = []
count, max_leaf = 0, 0
def check(depth, inv, product):
    global count, max_leaf
    count += 1
    j, removed = m, 0
    for i in missing:                  # sorted by slot index
        if i >= j:
            break
        j += 1
        removed += weights[i]
    # inv and product round down, so the amount subtracted rounds down.
    discount = (inv-S+product)*(M-c)//M
    upper = base + prefix[j]-removed-discount
    if upper < S:
        max_leaf = max(max_leaf,upper)
        return
    assert depth < len(first)
    h,i = first[depth]
    check(depth+1,inv+S//h,product*(h-1)//h)
    missing.append(i)
    check(depth+1,inv,product)
    missing.pop()

check(0,0,S)
assert count == 14885
assert max_leaf == 999999755042
```

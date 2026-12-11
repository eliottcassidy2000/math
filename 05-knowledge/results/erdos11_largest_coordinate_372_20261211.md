# Erdős #11: at least 372 new Wieferich primes for a finite exponent cover

2026-12-11. The finite one-row-per-prime construction of [Granville–Soundararajan](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf) cannot cover with 371 or fewer distinct base-two Wieferich primes beyond 1093 and 3511. The new step is to force many orders to occupy the largest surviving prime coordinate. This extends [Shannon's core](shannon_erdos11_wieferich_cover_core_20261211.md), the [cyclotomic slot computation](erdos11_wieferich_cyclotomic_capacity_230_20261211.md), and the later [shared-deficit CRT discount](https://github.com/eliottcassidy2000/math/commit/d332177c5a5b7c3c9317606bec56dc84f3ab8d83). It does not rule out individual counterexamples.

## 1. The largest-coordinate toll

Augment any putative cover with the six core rows of periods 6, 20, 21, 156, 364, 1755 if absent, with arbitrary residues. Let q>13 be the largest prime factor in any remaining modulus, and let j count new Wieferich rows whose period is divisible by q. Among ordinary rows only the row at prime q can involve that coordinate: an ordinary period is p times a divisor of p−1 and its largest prime factor is p. The six core periods never involve q.

Fix all CRT coordinates other than q. Each q-dependent row forbids at most a 1/q fraction of the q-adic lifts. If j<q−1, a point surviving the q-independent rows always has a surviving lift. Since the system was a cover, the q-independent rows must already cover; delete the whole q-group and repeat. Eventually either all prime factors are ≤13 or there is a largest q with j≥q−1. Thus for m=371 we need only q≤372 and ordinary primes at most q. Write q=13 for the smooth case and use j=0 there.

At the tight value j=q−1, every q-dependent row must activate at every point surviving the q-independent rows, and every dependent modulus must have q-valuation exactly one, provided there is at least one such point. Otherwise fewer than q lifts' worth of classes are forbidden. For a dependent period h the projection of its class to the q-independent coordinates has density q/h. So if U is an upper bound for the coverage of the q-independent rows, each of the j new rows needs q/h≥1−U. The best possible smallest projection density among those j rows is bounded by the j-th largest available q/h slot of valuation one. This gives an extra exclusion test.

## 2. Effective weights

Let M=49140 and C₀=13348/M, the sharp six-row bound. Write the actual core coverage as C₀−Δ. For each external period h, take the subset of core rows whose periods are coprime to h. Define K_h as the sum of their individual densities, less 1/420 if both periods 20 and 21 belong. The coverage of this subset is at least K_h−Δ: when adding the omitted core rows, charge the mandatory 20–21 overlap once if not already charged in the subset. If one row is in the subset, use its compulsory intersection with the other when adding the latter; if neither is in the subset, add them as a pair.

CRT then bounds the uncovered contribution of period h by (1−K_h+Δ)/h. The total raw reciprocal mass of the external rows in every case here is <1, as certified below. Consequently C₀−Δ plus the discounted weights is maximized at Δ=0. This applies also to every subsystem containing the core, including the q-independent rows. We use all ordinary primes at most q other than the four ordinary core primes, even if they were absent from the given system.

For new rows use the [Dorais–Klyve threshold](https://cs.uwaterloo.ca/journals/JIS/VOL14/Klyve/klyve3.html) P=6.7×10^15 and the same slot capacities as in the 230-bound, now through order 2000. A new prime with order h spends its square in Φ_h(2), even after small prime factors are removed. In the computation a small prime ell can be skipped unless ell divides h or ell≡1 mod h: if ell divides Φ_h(2) and ell does not divide h, the simple roots of X^h−1 modulo ell partition into their exact-order cyclotomic factors, so 2 has exact order h there. All orders above 2000 get the unrestricted virtual weight 1/2001 in either largest-factor class. For the valuation-one projection test their virtual weight is q/2001.

The largest-case raw budget is 836310933162/10^12. After the coordinate and projection tests, the largest discounted bound is 999412703741/10^12, at q=73 with j=73. Therefore no such full cover exists.

## Integer certificate

```python
from math import gcd, isqrt

S, N, m, M, c = 10**12, 2000, 371, 49140, 13348
P, B = 6_700_000_000_000_000, 65536
core = [6,20,21,156,364,1755]
ceil = lambda a,b: (a+b-1)//b
sieve = bytearray(B+1)
pr = []
for p in range(2,B+1):
    if not sieve[p]:
        pr.append(p)
        for j in range(p*p,B+1,p):
            sieve[j] = 1

def weight_num(h):
    cop = [d for d in core if gcd(d,h)==1]
    return M - sum(M//d for d in cop) + (M//420 if 20 in cop and 21 in cop else 0)

lpf, divs = [0]*(N+1), [[] for _ in range(N+1)]
for p in pr:
    for h in range(p,N+1,p):
        lpf[h] = p
for d in range(1,N+1):
    for h in range(2*d,N+1,d):
        divs[h].append(d)
phi = [0]*(N+1)
slots = []
for h in range(1,N+1):
    v = (1<<h)-1
    for d in divs[h]:
        v, rem = divmod(v,phi[d])
        assert rem == 0
    phi[h] = v
    if v < P*P:
        continue
    for p in pr:
        if p%h == 1 or h%p == 0:
            while v%p == 0:
                v //= p
    a, z = 0, 1
    while v >= z*P*P:
        z *= P*P
        a += 1
    if a and v < z*(B+1) and isqrt(v)**2 != v:
        a -= 1
    slots.extend([(h,lpf[h],ceil(S*weight_num(h),M*h),ceil(S,h))]*a)

ordinary = {}
raw, eff = 0, 0
qs = [p for p in pr if 13<=p<=m+1]
for p in (p for p in pr if p<=m+1):
    w = 0
    if p>2 and p not in (3,5,7,13):
        x,h = 2%p,1
        while x != 1:
            x,h = 2*x%p,h+1
        d = p*h
        raw += ceil(S,d)
        w = ceil(S*weight_num(d),M*d)
        eff += w
    ordinary[p] = (eff, raw, w)

tail = ceil(S,N+1)
def take(prefix,k):
    a = min(k,len(prefix)-1)
    return prefix[a]+(k-a)*tail

best, filtered = [], 0
for col in (2,3):  # discounted, then raw
    ordered = sorted(slots,key=lambda z:z[col],reverse=True)
    best.append(0)
    for q in qs:
        low, high = [0], [0]
        for z in ordered:
            if z[col] < tail:
                break
            if z[1] <= q:
                seq = high if q>13 and z[1]==q else low
                seq.append(seq[-1]+z[col])
        for j in ([0] if q==13 else range(q-1,m+1)):
            w = ordinary[q][col-2]
            if col == 2:
                w += ceil(S*c,M)
                if q>13 and j==q-1:
                    projections = [ceil(S*q,h) for h,l,*_ in slots
                                   if l==q and h%(q*q)!=0]
                    weakest = (projections[j-1] if len(projections)>=j
                               else ceil(S*q,N+1))
                    U = w-ordinary[q][2]+take(low,m-j)
                    if U+weakest < S:
                        filtered += 1
                        continue
            best[-1] = max(best[-1],w+take(low,m-j)+take(high,j))
assert filtered == 67
assert best == [999412703741,836310933162]
```

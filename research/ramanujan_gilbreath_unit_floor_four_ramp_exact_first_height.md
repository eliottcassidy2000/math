# Exact first unit-floor four-ramp strip, and the next blocked scan

This is a finite companion to the [four-ramp Pell construction](https://github.com/eliottcassidy2000/math/blob/45e94da926758490805b2a5dba6ec5c5f2cf5b/research/gilbreath_four_ramps_pell_hasse_cold_delay_20261214.md) and the [scaled-floor improvement](https://github.com/eliottcassidy2000/math/blob/39b750fd5e2e44d278c314f209317b31e11bbae0/research/gilbreath_pell_double_mountain_cold_delay_20261214.md). The [actual-prime sieve tail](https://github.com/eliottcassidy2000/abstract-structures/blob/f3d9db951bec017b2f49c8e76e172a74c0f61db0/abstract-concepts/gilbreath-cold-step-two-consecutive-prime-sieve-tail.md) addresses a different question.

Let C_b be the list 2,4,…,2b,2b−2,…,4 and A_b the list 2,4,…,2b. The cold gaps for r ramps are floor(r/2) copies of C_b followed by A_b for odd r and by 2 for even r. Append one gap of 2b−8 or 10, respectively. Thus the first hot half-difference is 4; all earlier half-differences equal 1. Only b≥5 is considered since the terminal gap must be positive and the cap is 2b.

* Four ramps: the exact first admissible height is **b=599** (cap 1198, 2392 cold comparisons), for this specified unit-floor and terminal gap. Through b=6000 the admissible heights are 599, 2036, 2839, 3961, 5741.
* Five through eight ramps: no admissible height b≤6000 in these specified words. This does not eliminate other terminal gaps, unequal peaks, or larger heights.

To replay without enumerating every offset for every prime, set L=2(b²−1) and E=2b². Each ascent has offsets jL+n(n+1), 0≤n≤b, and each descent has offsets jL+E−n(n−1), 1≤n≤b. Include the hot endpoint separately. Both polynomials are periodic in n modulo p, so at most p different n per chart suffice. Overlapping chart endpoints cause no issue: count labels from the gap list, not from the formal charts. Every p larger than the number of actual labels automatically has a hole.

The first four-ramp height also passes a shorter analytical certificate. At odd primes >1024, among the up to four linear forms testing membership in translated square images, merge equal centers whose signs agree. Opposed forms can clash only for p≡3 mod 4 dividing 4b²+1, 5, or 8b²−3. The first is a circle norm, the second is split, and at b=599 the third is 5·574081 with 574081 prime (trial division up to 757 suffices), also split. For m≤4 distinct remaining forms, the signed nonsquare expansion has at least p/16−(17/16)√p−4 survivors by [Weil's character bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/); 17=6+8+3 comes from the pair, triple and quadruple terms. This leaves more than one residue, so adding the terminal hot endpoint cannot remove all holes. The exact finite test checks the remaining primes without a character estimate.

In the normalized binary chart the entire cold first-difference row is all ones until its final zero. Rule 90 kills the interior on the next row regardless of how many ramps made it. The odd-prime chart centers distinguish these words anyway: center collisions between opposed charts at an inert prime matter, whereas equality of centers between same-sign charts just removes a redundant form. This is why a gluing dictionary needs the character mark as well as the geometric center. It is not a tournament Hamilton-path theorem or an absolute descent construction.

## Exact replay (Python 3)

```python
from math import isqrt

def primes(n):
    a = bytearray([1])*(n+1)
    a[:2] = b'\0\0'
    for p in range(2,isqrt(n)+1):
        if a[p]:
            for i in range(p*p,n+1,p):
                a[i] = 0
    return [i for i,v in enumerate(a) if v]

P = primes(48002)

def admissible(r,b):
    k,odd = divmod(r,2)
    L,E = 2*(b*b-1),2*b*b
    end = k*L + (b*(b+1) + 2*b-8 if odd else 12)
    labels = k*(2*b-2) + (b if odd else 1) + 2
    for p in P:
        if p > labels:
            return True
        S = {end%p}
        for j in range(k+odd):
            S.update((j*L + n*(n+1))%p for n in range(min(b+1,p)))
            if j < k:
                S.update((j*L + E - n*(n-1))%p
                         for n in range(1,min(b,p)+1))
        if len(S)==p:
            return False
    return True

assert [b for b in range(5,6001) if admissible(4,b)] == [599,2036,2839,3961,5741]
assert all(not admissible(r,b) for r in range(5,9) for b in range(5,6001))
```

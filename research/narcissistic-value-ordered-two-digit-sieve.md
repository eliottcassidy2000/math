# Value-ordered two-digit Armstrong numbers: all radices at once

The [radix-ordered Gaussian count](https://github.com/eliottcassidy2000/math/blob/1a5d20be595d4e0b492dc51bfb54c18d4872343e/research/narcissistic-two-digit-gaussian-seam-and-prime-obstruction.md) fixes a base b and counts two-digit Armstrong numbers by divisors of b²+1. Instead fix a **value ceiling** X and allow every radix. Let I(X) count incidences (n,b) with 1≤n≤X and n a two-digit Armstrong number in base b. Let P(X) count the prime values among these incidences. Then
```
I(X) = (3/(4π²)) sqrt(X) (log X)² + O(sqrt(X) log X),
P(X) = O(sqrt(X)).
```
Moreover each prime counted here occurs in exactly one two-digit radix. The first estimate counts incidences, not distinct composite values. Neither estimate concerns digit lengths other than two.

## Exact reversal of the order of summation

Let the digits be a,c. The defining equation is ab+c=a²+c². Thus c≥2 and b=a+c(c−1)/a. Conversely a,c positive with c≥2 and a | c(c−1) give a valid radix: b>a and a(b−c)=a²−ac+c²−c≥3c²/4−c>0. The pair and the marked incidence determine one another.

Put R=sqrt(X). In the sum over a≤R, there are 2^ω(a) classes of c modulo a, because at each prime power c is 0 or 1 independently. The inner count is sqrt(R²−a²)·2^ω(a)/a+O(2^ω(a)). The identity 2^ω(a)=Σ_(d|a) μ²(d) gives Σ_(a≤R)2^ω(a)=O(R log(2R)). Replacing sqrt(R²−a²) by R costs O(R log(2R)): their difference is at most a²/R and Σ_(a≤R) a·2^ω(a)≤R·O(R log(2R)). Finally
```
Σ_(a≤R) 2^ω(a)/a
= Σ_(j²≤R) μ(j)/j² · Σ_(uv≤R/j²) 1/(uv)
= log²(R)/(2ζ(2)) + O(log(2R)).
```
The inner harmonic triangle is log²(y)/2+O(log(2y)), by rounding one harmonic sum and integrating the other. The j-series has finite logarithmic moments, and the omitted tail when extending the leading coefficient is O(R^−1/2). This proves the stated coefficient.

## Prime values have a unique orientation

If n is prime then gcd(a,c)=1 and the entire divisor a must go on c−1, not c. Equivalently c=at+1 with integer t≥1, and
```
n = a²+(at+1)²,      b = a(1+t²)+t.
```
A prime with a positive two-square representation has only one unordered pair, by unique factorization in the Gaussian integers. Also c>a, so the orientation is forced. The prime 2 does not qualify.

## The two-way upper sieve

Since at≤R, every counted pair lies in a≤sqrt(R) or in t≤sqrt(R). Enlarge each half: with the smaller coordinate v fixed, let the other run through 1,…,floor(R/v). This length L is at least sqrt(R)−1.

Use the dimension-one upper-bound sieve (e.g. Chapter 2 in [Kevin Ford's sieve notes](https://ford126.web.illinois.edu/sieve2023.pdf)) at z=L^η for a fixed sufficiently small positive η. Use only odd primes p≡1 mod 4. In the varying coordinate a at fixed t the quadratic has discriminant −4; it has two roots except when p | t²+1, when it is linear with one root. In the varying coordinate t at fixed a the discriminant is −4a⁴; it has two roots except when p | a, when it is constant 1. These root assertions follow by completing the square, with the linear case giving coefficient 2t≠0. For squarefree d the interval discrepancy is bounded by 2^ω(d) from CRT. The baseline two-root model has dimension one by Mertens in the progression 1 mod 4; decreasing individual root counts preserves the uniform upper dimension hypothesis. At level D=z^s for fixed sufficiently large sieve parameter s, the total remainder, bounded by Σ_(d≤D) τ(d)^O(1), is O(L^1/2) by taking η sufficiently small. Small prime values n≤z contribute O(sqrt(z)) since n is at least the square of the varying coordinate. Thus the fiber count is
```
≪ L/log L · W(v) + O(L^1/2),
W(v) = product_(p|Q(v), p≡1 mod 4) (1+2/(p−2)),
Q(v) = v or v²+1.
```
This W majorizes the ratio of altered to baseline sieve factors, even when both roots disappear. In both cases Σ_(v≤T) W(v)≪T: expand into squarefree d | Q(v), with coefficients γ(d)=∏_(p|d)2/(p−2), and bound occupancy by 2^ω(d)(T/d+1). The main series converges; the errors for d≤T²+1 are bounded by ∏_(5≤p≤T²+1)(1+4/(p−2))≪log^C(2T)≪T. Partial summation gives Σ_(v≤T)W(v)/v≪log(2T). Summing the fiber bound therefore gives O(R) plus O(R^(3/4)) on each side. This is purely an upper sieve, with no assertion of a prime asymptotic.

## Census and the triangle consequence

The [replayed census](https://github.com/eliottcassidy2000/math/blob/dd25a3fd7541fb6d366c0f679348223948fc47e6/research/narcissistic-count-census-and-marked-twin-offset.md) lists totals by *radix*, not actual fixed values. The exact positive sequence for bases 2–16 is 1, 5, 11, 17, 30, 59, 62, 58, 88, 134, 87, 201, 103, **202**, 293. Including zero changes every entry; [the base-15 catalog](https://oeis.org/A161952) has 202 positive terms. As *values* among those totals, only 5, 17, 58 and 293 satisfy the marked two-digit criterion, in bases 3, 13, 17 and 138 respectively; the first, second and fourth are prime, and their (a,t) pairs are (1,1), (1,3), (2,8). The other three prime totals 11, 59 and 103 are all 3 mod 4, so none is a sum of two squares. The value 202 has the unordered square pair (9,11), but neither orientation passes a | c(c−1); the mixed-convention 203 fails the sum-of-two-squares test. These are value tests; the occurrence of 88 as a seven-vertex self-converse tournament count in the [radix-carry archive](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/radix_carry_moments_and_tournament_orbit_dictionary_20261205/README.md) does not enter the sieve.

Erasing all primes of this kind up to X+2 costs O(sqrt(X)) twin starts, independently of how many radices are allowed. In a three-prime shell (p,p+2,q) with 0<q−p≤H and all coordinates ≤X+2, it costs O(H sqrt(X)): fixing a marked prime in any of three slots permits at most H possible tuples. This removes the radix ceiling for the **two-digit** sector of the [earlier Armstrong erasure argument](https://github.com/eliottcassidy2000/math/blob/dd25a3fd7541fb6d366c0f679348223948fc47e6/research/ramanujan-armstrong-carry-obstruction-and-hardy-littlewood-erasure.md). It does not estimate the complementary prime triples or prove the Hardy–Littlewood deficit conjecture.

An exact finite check at X=10^6 gives 21,896 total incidences and 1,235 prime values. A direct replay is:
```python
from math import isqrt
from collections import Counter
X = 10**6
P = bytearray(b'\x01') * (X + 1)
P[:2] = b'\x00\x00'
for p in range(2, isqrt(X)+1):
    if P[p]:
        P[p*p::p] = bytes((X-p*p)//p+1)
C = Counter()
I = 0
for a in range(1, isqrt(X-4)+1):
    for c in range(2, isqrt(X-a*a)+1):
        if c*(c-1) % a == 0:
            I += 1
            n = a*a+c*c
            if P[n]:
                C[n] += 1
assert (I, len(C), max(C.values())) == (21896, 1235, 1)
```

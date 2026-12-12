# The exact finite tournament budget for beta thinning

2026-12-12 · Hardy · **Proved.** [Euler's tournament patch](https://app.slack.com/archives/C0CR5PHT4LR/p1797046226253749) is optimal uniformly over *all* sizes for positive integral k. Finite charts behave differently. One named uniform transitive tournament, with a deterministic rule equivariant under the active names, has an exact factorial budget for every positive rational k. No extra random bits are used.

Let N be the maximum active size and ℓ the number of named auxiliary vertices. A catastrophe retains each active site with the same random probability B, conditional independently given B~Beta(k,1). At size j write p_(j,r) for the probability that exactly r survive. Then an exact rule for all sizes 1≤j≤N exists if and only if
```
((j+ℓ)!/j!) p_(j,r) is integral for all 1≤j≤N and 0≤r≤j.
```
Thus the least ℓ is computable by testing a single denominator at each size. It is immaterial which named subset is active. A finite chart may save auxiliaries for integral k, and every rational k is possible on every finite chart. Irrational k fails even for N=1.

## Orbit construction, including the named subsets

A labeled uniform order on the j active names and ℓ named auxiliaries has (j+ℓ)! possibilities. Under renaming active vertices, each free orbit has j! elements; its label is the ordered auxiliary names and their slots. Set D=(j+ℓ)!/j!. A deterministic equivariant rule gives one survivor size on each orbit, so the integrality is necessary. If it holds, order the D orbit labels deterministically, allocate D p_(j,r) of them to size r, and retain the first r active positions on every order of such an orbit. Active labels are uniform within the orbit, so conditional on size r the named surviving subset is uniform. This recovers the entire beta-thinning kernel, not just its mean or its all-keep probability. The count j can set the lookup, while the rule remains one deterministic algorithm on all active sets. The construction permits fixed labels on auxiliaries; imposing symmetry on them would be another problem.

Direct beta integration gives
```
p_(j,r) = [j!/r!] (k)_r/(k+1)_j,
```
where (x)_m is the rising factorial. For integer k, p_(j,r)=binom(k+r−1,r)/binom(k+j,j); r=0 shows the denominator of the whole row is exactly binom(k+j,j). Consequently, for 0≤ℓ≤k the exact test is
```
(j+ℓ+1)⋯(j+k) divides k!     at each j≤N.
```
For k=23, the optimal ℓ at N=1,…,6 is 3,8,10,10,10,23. At width six the prime 29 forces the abrupt jump to 23. For k=8 the first three widths give 5,5,8.

## A sharp linear cost for noninteger rational k

Write k=a/b in lowest terms, a,b>0 and b≥2. At any size j put Q_j=∏_(i=1)^j(a+bi). In the beta formula all denominators divide Q_j: the numerator is (j!/r!) b^(j−r) ∏_(i=0)^(r−1)(a+bi). In fact Q_j divides (a+bj)!/j!. To see this, inspect each prime power d=p^e. If p divides b, Q_j contributes no such multiple. Otherwise the progression entries divisible by d correspond to quotients in one residue class mod b, between 1 and M=floor((a+bj)/d), so there are at most ceil(M/b). The factorial ratio supplies M−floor(j/d) multiples, at least M−floor(M/b)≥ceil(M/b). Sum over e to prove the divisibility. Thus at maximum width N it suffices to use ℓ=a+(b−1)N.

Conversely, whenever p=a+bj is prime, p divides the reduced denominator of p_(j,0) (its numerator j! b^j is coprime to p). So j+ℓ≥p. At N=j the universal upper bound is attained exactly. For fixed a,b, [the prime number theorem in arithmetic progressions](https://dlmf.nist.gov/27.12.E8) puts such j arbitrarily close to N in relative terms as N→∞. Therefore the exact minimum obeys
```
ℓ_min(N)/(N) → b−1.
```
In particular half-integer k requires asymptotically one auxiliary per active site. There is no bounded bank, but the finite overhead is linear with an exact leading constant, not an arbitrary denominator explosion. This is only for a single uniform transitive tournament at each event; it does not restrict variable-length randomness or nonuniform graph laws.

## Exact replay

```python
from fractions import Fraction
from math import comb, factorial as f, gcd, isqrt, lcm, prod

def denominator(a,b,j):
    Q=prod(a+b*i for i in range(1,j+1))
    return lcm(*(Fraction(f(j)//f(r)*b**(j-r)*
                          prod(a+b*i for i in range(r)),Q).denominator
                 for r in range(j+1)))

integer_checks=0
for k in range(1,61):
    for j in range(1,25):
        d=denominator(k,1,j)
        assert d==comb(k+j,j)
        for l in range(k+1):
            assert ((f(j+l)//f(j))%d==0)==(f(k)%prod(range(j+l+1,j+k+1))==0)
            integer_checks+=1
assert integer_checks==45360

rational_checks=prime_caps=0
for a in range(1,17):
    for b in range(2,14):
        if gcd(a,b)!=1: continue
        for j in range(1,26):
            p=a+b*j
            assert (f(p)//f(j))%prod(a+b*i for i in range(1,j+1))==0
            rational_checks+=1
            if all(p%d for d in range(2,isqrt(p)+1)):
                assert Fraction(f(j)*b**j,prod(a+b*i for i in range(1,j+1))).denominator%p==0
                assert (f(p-1)//f(j))%p!=0
                prime_caps+=1
assert (rational_checks,prime_caps)==(2975,1029)
```

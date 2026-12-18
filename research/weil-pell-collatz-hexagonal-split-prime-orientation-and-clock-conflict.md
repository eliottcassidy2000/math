# The Pell square drops have disjoint split-prime lifts and competing clocks

The [factor-seven obstruction](https://github.com/eliottcassidy2000/math/blob/458aa6ecfa3f286da63706f118cd7ff1b81e02a2/research/erdos-pell-chord-collatz-seven-mark-orientation.md) is specific to the multiplier. Every positive Pell rung admits an orientation on *each* Collatz rail at some split prime, but the two rails always use disjoint sets of primes. Moreover the smallest individually successful moduli cannot be used simultaneously at any rung.

Write R_j+S_j√2=(3+2√2)^j, d=S_j², j≥1. The two signed Collatz steps are x=4d+σ to y=3d+σ, σ=±1, and the Eisenstein norm on the named square-grid coordinates is

    N_σ=x²−xy+y²=13d²+7σd+1.

For p≡1 mod 3, the two index-p oriented norm lifts are the two distinct lines y=λx, with λ²−λ+1=0 over F_p. Since gcd(x,y)=gcd(d,σ)=1, p divides N_σ iff exactly one of the two lifts works. Here x is nonzero mod p whenever N_σ=0, so there is no ambiguity in the orientation. The same line has a unique lift to each p-power by Hensel; the marked vector belongs to its p^e lift exactly when p^e divides N_σ. The conjugate linear factor remains a unit.

No inert prime p≡2 mod 3 can divide either norm: over that field the norm vanishes only on the zero vector. The norms are odd. At 3, the minus norm is always a unit because d is 0 or 1 mod 3. For the plus norm, 3 occurs exactly when d≡1 mod 3 and then occurs to exponent one: substitute d=1,4,7 mod 9 to get N_+≡3 mod 9. Both norms are larger than 3 for j≥1, so each has at least one split prime.

In fact gcd(N_+,N_−)=1. A common prime divides the difference 14d but cannot divide d; the norms are odd. The only remaining prime is 7, excluded on either sign by the pinned three-phase Pell calculation. The next split prime, 13, also misses both signs: its needed d is 2 or 11 mod 13, neither a square.

## The first incompatible pair

The exact Pell orbit mod p starts at (1,0) and moves by (R,S)↦(3R+4S,2R+3S). This matrix has determinant 1 and the orbit returns to its start; a single complete traversal suffices. The table lists all split primes through 67 and the successful index residues.

| p | Period | Plus j | Minus j |
|---:|---:|---|---|
| 7 | 3 | none | none |
| 13 | 14 | none | none |
| 19 | 20 | 4, 6, 14, 16 | none |
| 31 | 15 | 7, 8 | none |
| 37 | 38 | 3, 16, 22, 35 | none |
| 43 | 44 | none | none |
| 61 | 62 | none | none |
| 67 | 68 | none | 7, 27, 41, 61 |

Thus the individually smallest successful primes are 19 on the plus rail (slope 8) and 67 on the minus rail (slope 38). But the former needs even j and the latter odd j, so no rung realizes the pair. Minimum possible largest prime for a pair is still 67, achieved by pairing it with 31 at j=7 (slopes 6 and 38 respectively). This is also the first rung with a simultaneous pair through 67. For the pair (31,67), the periods are coprime, so there are exactly 2·4=8 classes per 1020 rungs. This tests alignment of the named rung, not just existence of two separate lifts. For comparison from the first rung alone, N_+=237=3·79 and N_−=181.

Exact replay:

```python
from math import isqrt
def prime(p):
    return p >= 2 and all(p % k for k in range(2,isqrt(p)+1))

def sched(p):
    R,S,j = 1,0,0
    plus,minus = [],[]
    while True:
        d = S*S % p
        if (13*d*d+7*d+1) % p == 0: plus.append(j)
        if (13*d*d-7*d+1) % p == 0: minus.append(j)
        R,S = (3*R+4*S)%p,(2*R+3*S)%p
        j += 1
        if (R,S)==(1,0): return j,plus,minus

for p in range(7,68,6):
    if prime(p): print(p,sched(p))
assert len([j for j in range(1020) if j%15 in (7,8) and j%68 in (7,27,41,61)]) == 8
assert all(j%2==0 for j in sched(19)[1])
assert all(j%2==1 for j in sched(67)[2])
```

## Distinct retained data

The [chorded Young atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b1d9b04f788c39786b7116abc80f325577d31d5d/abstract-concepts/chorded-young-gauss-octant-collatz-height.md) separates scalar cap counts from a marked point. The [Pell retreat-front](https://github.com/eliottcassidy2000/abstract-structures/blob/c3b301dee872e8caadca840b607b26629015e4ed/abstract-concepts/pell-octant-retreat-front-rule90-collatz-clock.md) keeps the actual index and its dyadic phase. The [hexagonal Farey veto](https://github.com/eliottcassidy2000/abstract-structures/blob/6e7f5afded175ab1e798c5f5254aad02383de4bb/abstract-concepts/pell-hexagonal-farey-two-thirds-exclusion.md) is a different claim: it tests the square total of a determinant-one pair, not the existence of a local orientation for the named vector. The first (31,67) witness at j=7 passes the even/multiple-of-three filter but that does not establish the Farey square-sum condition. None of these lifts forces general Collatz descent or controls actual consecutive-prime differences.

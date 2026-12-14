# Exact first quarter cost for sheets 2, 3, 5: 45H/4

The [three-axis 47H/4 construction](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md) is not first. In the bank {2,3,5}, the exact first normalized cost with reduced denominator four is **45/4**, and the signed discrepancy is unique up to sign. This is a finite exact result for the mixed cycle-trade model, not a claim about #600.

## Certificate reduction

Use the [bounded block and prefix norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). At cost through 47/4, any b>1 has b≥7 since b is coprime to 30; the 5-axis is then binary and even the smallest high direction would cost at least 14. Such a block has integral cost and could not accompany a quarter block (a high 5-slice alone costs at least 5). In b=1 a quarter cost needs all three high directions, since binary axes factor out. The exponent ranges are 0..3, 0..2, 0..2 respectively. In particular write the three 5-columns as matrices Z, −Z−5Q, 5Q (four 2-rows and three 3-columns).

Each matrix sums to zero on every row and column. The entry modulus on Z and Q is the product of row modulus (1,1,2,4) and column modulus (1,1,3). Orient Q so its first nonzero entry is positive. The 5-prefix bill is (||Z||₁+5||Q||₁)/4. Thus ||Z||₁+5||Q||₁≤47. As Q has a nonzero zero-line rectangle or larger support, ||Q||₁≥4, so only Q of absolute mass at most 9 and Z of absolute mass at most 27 need enumerating.

## Replay (Python 3, standard library)

```python
from itertools import product

def matrices(L):
    rows = []
    for g in (1, 1, 2, 4):
        rows.append([(x, -x-z, z, abs(x)+abs(x+z)+abs(z))
                     for x in range(-L,L+1) if x % g == 0
                     for z in range(-L,L+1) if z % (3*g) == 0
                     if abs(x)+abs(x+z)+abs(z) <= L])
    for a,b,c in product(*rows[:3]):
        x = -a[0]-b[0]-c[0]
        z = -a[2]-b[2]-c[2]
        mass = a[3]+b[3]+c[3]+abs(x)+abs(x+z)+abs(z)
        if mass <= L and x % 4 == 0 and z % 12 == 0:
            yield mass, a[:3]+b[:3]+c[:3]+(x,-x-z,z)

def raw_norm(A):
    N = 0
    for i,j,k in product(range(4),range(3),range(3)):
        w = A[3*i+j][k]
        prefixes = (sum(A[3*t+j][k] for t in range(i)),
                    sum(A[3*i+t][k] for t in range(j)),
                    sum(A[3*i+j][t] for t in range(k)))
        N += max(abs(v)+abs(v+w) for v in prefixes)
    return N

Q = [(m,q) for m,q in matrices(9) if next((v for v in q if v),0)>0]
Z = list(matrices(27))
seen = mixed = 0
best, winners = 94, []
for m,q in Q:
    for n,z in Z:
        if 5*m+n > 47:
            continue
        seen += 1
        A = tuple((u,-u-5*v,5*v) for u,v in zip(z,q))
        if not any(map(any,A[6:])) or not any(map(any,A[2::3])):
            continue
        mixed += 1
        N = raw_norm(A)
        if N % 4 != 2 or N > best:
            continue
        if N < best:
            best, winners = N, []
        winners.append(A)

assert (len(Q),len(Z),seen,mixed,best,len(winners)) == (5,331,343,168,90,1)
assert winners[0] == ((-4,-1,5),(1,4,-5),(3,-3,0),
                      (2,3,-5),(1,-6,5),(-3,3,0),
                      (2,-2,0),(-2,2,0),(0,0,0),
                      (0,0,0),(0,0,0),(0,0,0))
```

The exact computation was run independently in JavaScript with the same row parametrization and original sitewise prefix norm. All candidates with a reduced denominator four have raw numerator 2 mod 4 over the divisor 8; the minimum 90 gives 45/4. In actual base sites this is 1350 (H=120). All row/column sums, modulus checks and allowed exponents follow from construction; the norm's realizability direction is essential.

## Structural handoff

The [missed-interaction card](https://github.com/eliottcassidy2000/abstract-structures/blob/62984e8d97d2a0d3ac502e0d1f815918475cac6a/concepts/hidden-mixed-direction/README.md) supplied two distinct fixes: signed mass cuts the candidate space first, then the maximizing direction must be evaluated at each site. The [earlier all-pairs derivation](https://github.com/eliottcassidy2000/math/blob/965d37bb734f2472487d073f35611043c7065b37/research/mixed_prime_two_sheet_first_fraction_all_pairs_20261214.md#archive-transfers-and-finite-check) records the same session's three historical draws (full-root cancellation, dyadic congruence, and capacity versus deterministic minimum). Here cancellation parametrizes the last row and column; dyadic congruence filters the costs after normalization, and the fixed 5-prefix bill replaces a probabilistic or support-only bound. In a concurrent check, [the two-smallest-sheet theorem](https://github.com/eliottcassidy2000/math/blob/5d8295a31f6a61da88decb1abd6cbee5a6e0e22a/research/mixed_prime_first_fraction_universal_two_smallest_sheets_20261214.md) extends the first half-integer result to arbitrary banks. It does not assert a quarter threshold. Next: determine whether nearby third and fourth sheet primes can lower 45/4, or produce a new denominator first.

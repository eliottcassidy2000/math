# The first quarter cost for sheets 2, 3, 5 is 45H/4

**Exact bounded classification.** For the bank {2,3,5}, with H=120, the first normalized minimum degree with reduced denominator four is **45/4**, or 1350 actual sites. There is exactly one discrepancy up to sign there. This improves the [47/4 witness](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md). At 47/4 there is also exactly one discrepancy up to sign. Neither statement concerns an unrestricted Erdős problem.

Index slices by 5-exponent, rows by 2-exponent and columns by 3-exponent. One orientation of the minimum is:

    A0:            A1:            A2:
    -4  1  3       -1  4 -3        5 -5  0
     2  1 -3        3 -6  3       -5  5  0
     2 -2  0       -2  2  0        0  0  0

The 5-prefix cost alone is 38/4; sitewise maxima across all three directions give 90/8. In particular a quarter can occur even with the last 5-slice binary on both other axes; the denominator is created by the competing prefixes, not by a large support in that slice.

## Finite certificate and exhaustiveness

Use the [block/prefix norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md) and [coordinate atom bound](https://github.com/eliottcassidy2000/math/blob/9589bda3043ffd8e71d0659b2ca391b277ccd4c0/research/mixed_prime_first_fraction_all_banks_atom_bound_20261214.md). A quarter requires a b-block high in all three axes, since a binary factor strips out and leaves denominator at most two. The entire budget 47/4 excludes a high 5-axis for any b≥2 (the prime-free indices other than 1 are at least 7). It also excludes 5-exponent ≥3. Thus consider only b=1 and slices D=A₀, B=A₂≠0 and C=−D−B. The 5-prefix cost is (||D||₁+||B||₁)/4. All entries of B are multiples of 5, and the atom bound gives ||B||₁≥20. Therefore ||B||₁≤47 and ||D||₁≤27. In D, every entry has magnitude ≤27/4, excluding 2-exponent ≥4 and 3-exponent ≥3. In B, the same bound with 47/4 and multipliers 5 on every entry excludes those exponents too. The 4-by-3 grid therefore contains all possibilities. Row and column sums vanish in each slice and its entries have the divisibility required by their coordinates; these properties then hold for C. No primality or floating point search is used.

The following standalone replay enumerates the 686 candidate pairs and gives two oriented discrepancies at each of 90/8 and 94/8, and none at any lower quarter. No other block can accompany either quarter within the budget (it would have cost ≥1).

~~~python
from collections import Counter

def arrays(cap, scale):
    rows = []
    for i in range(3):
        f = scale * 2**max(i-1, 0)
        opts = []
        for x in range(-cap, cap+1):
            for z in range(-cap, cap+1):
                row = (x, -x-z, z)
                m = sum(map(abs, row))
                if m <= cap and x % f == z % (3*f) == 0:
                    opts.append((row, m))
        rows.append(opts)

    def extend(i, A, total, x, z):
        if i == 3:
            row = (-x, x+z, -z)
            m = total + sum(map(abs, row))
            if m <= cap and x % (4*scale) == z % (12*scale) == 0:
                yield A + (row,), m
            return
        for row, m in rows[i]:
            if total+m <= cap:
                yield from extend(i+1,A+(row,),total+m,x+row[0],z+row[2])
    return list(extend(0, (), 0, 0, 0))

def norm(A):
    total = 0
    for k in range(3):
        for i in range(4):
            for j in range(3):
                v = A[k][i][j]
                a = sum(A[k][u][j] for u in range(i))
                b = sum(A[k][i][u] for u in range(j))
                c = sum(A[u][i][j] for u in range(k))
                total += max(abs(w)+abs(w+v) for w in (a,b,c))
    return total

hi = [(B,b) for B,b in arrays(47,5) if b]
lo = arrays(27,1)
assert (len(hi),len(lo)) == (10,331)
out = Counter()
tests = 0
for B,b in hi:
    for D,d in lo:
        if b+d > 47:
            continue
        tests += 1
        C = tuple(tuple(-x-y for x,y in zip(R,S)) for R,S in zip(B,D))
        n = norm((D,C,B))
        if n <= 94 and n % 4 == 2:
            out[n] += 1
assert tests == 686
assert out == {90:2,94:2}
~~~

The old archive comparison is [unequal first-carry depth](https://github.com/eliottcassidy2000/math/blob/76905bc87fe2f589f7c1748a8d88873b34c99b00/01-canon/theorems/THM-3446-weighted-depth-commuting-hensel-lattice-action.md): charge the two visible boundary slices first, then reconstruct the middle from cancellation, rather than independently choosing all three. The Hensel theorem concerns freedom of an action, not this finite minimum. The first two quarter levels in this range are in fact independent of every additional prime.

## Extension to every bank through 47/4

**Universal census.** A bank containing 2,3,5 has exactly one quarter-denominator discrepancy up to sign at each of 45/4 and 47/4, and no other through 47/4. A bank not containing all three has no quarter-denominator discrepancy through 47/4.

A quarter needs a block with at least three high directions. All such blocks with b≥2 are excluded by the two-high charge b(s+r): the sum of the two largest of three distinct primes is at least 8. In b=1, four high directions are excluded because the sum of the two largest would be at least 5+7=12. The same two-high charge leaves only high triples {2,3,5} and {2,3,7}; strip all other binary factors. For {2,3,7}, the high 7-slice B is forced binary in 2 and 3 and has amplitude 7, since 47/4<2·7. It lies at exponent two. The 7-prefix cost leaves ||D||₁≤19. With B fixed up to sign, the exact replay already given needs only this additional check:

~~~python
B = ((7,-7,0),(-7,7,0),(0,0,0),(0,0,0))
choices = arrays(19,1)
assert len(choices) == 79
for D,d in choices:
    C = tuple(tuple(-x-y for x,y in zip(R,S)) for R,S in zip(B,D))
    n = norm((D,C,B))
    assert n > 94 or n % 4 != 2
~~~

The displayed {2,3,5} costs cannot be combined with any other nonzero block through 47/4, since every nonzero block costs at least one. This proves the all-bank statement. It does not establish that the first quarter in every bank is supported on its three smallest primes when they differ from 2,3,5.

# The first quarter cost on sheets 2,3,5 is 45H/4

Euler’s [47H/4 construction](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md) attains the three-axis denominator bound. The minimum quarter cost is smaller: **45H/4**, with exactly one signed footprint up to reversal. This holds on the 2,3,5 bank and on adjoining any sheet primes larger than 45/4. On the three-sheet bank H=120, so the first quarter costs 1350 base sites.

Write X,Y,Z for slices at 5-exponent 0,1,2, with rows indexed by 2-exponent and columns by 3-exponent. The minimizing X and Z in units of the sheet product are

    X = (-4, 1, 3)      Z = ( 5,-5,0)
        ( 2, 1,-3)          (-5, 5,0)
        ( 2,-2, 0)          ( 0, 0,0)

and Y=−X−Z. The three sitewise-max cost layers are

    ( 4, 7, 3)          ( 9, 8,3)          (5,5,0)
    ( 2, 3, 3)          ( 7, 7,3)          (5,5,0)
    ( 2, 2, 0)          ( 2, 2,0)          (0,0,0)

The sum is 90, and normalization divides by 8. The absolute weights sum to 76, so the raw normalized degree is 19/2 and padding costs 7/4.

## Why the exhaustion is small

Use the [bounded-core quotient](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md) with budget 47/4. The only prime-free blocks besides b=1 are b=7 and b=11 when allowed. Their individual cost scales are below twice their first threshold, so any contributions are integral. A fractional denominator four must already be in b=1, and neither of these exterior blocks can accompany one in this budget: if b≥7 is occupied, the b=1 budget is at most 19/4, where at least one axis (5) is forced binary, so there is no quarter.

In b=1 the exponent boxes are 0..4, 0..3, 0..2. A nonzero Z is necessary or the 5-axis is binary. The 5-direction’s budget alone equals (|X|₁+|Z|₁)/4. Therefore |Z/5|₁≤9 and, by zero sum, ≤8, and |X|₁≤47−|Z|₁. Both X and Z/5 are zero-line matrices with site divisor 2^max(i−1,0)·3^max(j−1,0). Y is then determined. Taking first nonzero entry of Z positive is the only symmetry quotient. These restrictions leave five Z choices and 343 joint choices to check before computing the full norm. Exactly one quarter survives at numerator 90 and one at numerator 94, with denominator eight before reduction.

## Self-contained replay

~~~python
from collections import Counter

def matrices(B):
    choices = []
    for f in (1, 1, 2, 4, 8):
        h = B // (2*f)
        rows = []
        for u in range(-h, h+1):
            for v in range(-h, h+1):
                for w in range(-h, h+1):
                    z = -u-v-w
                    R = tuple(f*x for x in (u,v,w,z))
                    m = sum(map(abs,R))
                    if w%3 == 0 and z%9 == 0 and m <= B:
                        rows.append((m,R))
        choices.append(sorted(rows))
    def visit(i, totals, budget, tail):
        if sum(map(abs,totals)) > budget:
            return
        if i == 0:
            row = tuple(-x for x in totals)
            yield (row,)+tail
            return
        for c,row in choices[i]:
            if c > budget: break
            yield from visit(i-1,tuple(x+y for x,y in zip(totals,row)),
                             budget-c,(row,)+tail)
    yield from visit(4,(0,0,0,0),B,())

def norm(A):
    C=0
    for k in range(3):
        for i in range(5):
            for j in range(4):
                w=A[k][i][j]
                a=sum(A[h][i][j] for h in range(k))
                b=sum(A[k][h][j] for h in range(i))
                c=sum(A[k][i][h] for h in range(j))
                C+=max(abs(a)+abs(a+w),abs(b)+abs(b+w),abs(c)+abs(c+w))
    return C

tested=0
quarters=Counter()
for S in matrices(8):
    if next((x for row in S for x in row if x),0) <= 0: continue
    Z=tuple(tuple(5*x for x in row) for row in S)
    for X in matrices(47-sum(abs(x) for row in Z for x in row)):
        tested+=1
        Y=tuple(tuple(-x-z for x,z in zip(U,V)) for U,V in zip(X,Z))
        C=norm((X,Y,Z))
        if C<=94 and C%4==2: quarters[C]+=1
assert tested==343
assert quarters=={90:1,94:1}
~~~

Every row entry in the enumeration has magnitude at most half its row’s absolute mass (the row sums to zero), which proves the search bound on each row’s integer coordinates. The last remaining row is forced by the column sums and has scale one. The exact test keeps the sitewise maximum; replacing it by the maximum of axis totals does not detect the obstruction.

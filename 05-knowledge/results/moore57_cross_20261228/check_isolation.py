"""A Latin positive control, a near miss, and integer bounds. No 57-graph claimed."""
from fractions import Fraction
from math import comb
from isolation import exceptional, inverse_returns


def build(offsets):
    rows = []
    special = []
    for h in range(7):
        for b in range(8):
            if not (h or b):
                continue
            if b == 1 and h in offsets:
                special.append(len(rows))
            def image(i):
                f, u = divmod(i, 8)
                s = offsets[(offsets.index(h)+u) % len(offsets)] if b == 1 and h in offsets else h
                return 8*((f+s) % 7) + (u+b) % 8
            rows.append([image(i) for i in range(56)])
    return rows, special


def balance(n, s):
    a, r = divmod(s, n)
    return (n-r)*a*a + r*(a+1)**2


assert comb(57, 4)-comb(57, 2) == 393414
assert comb(56, 4) == 367290 and comb(9, 5) == 126
assert 166320+51*(1540-196) == 234864
assert (7*56)**2 == 7*8*14**3
minimum = 42*balance(8,56) + 24*balance(8,14) + min(
    balance(36, 280+m)+2*balance(24, 56-m)+balance(16, m) for m in range(57))
assert minimum == 19544
print("inverse-return squared mass at least", minimum)
# The label change rotates the four exceptional shifts within each column.
rows, special = build([0, 1, 2, 4])
f, bad = exceptional(rows)
assert bad == special
assert len(set(f)) == 7 and all(f[i] == f[8*(i//8)] for i in range(56))
c = inverse_returns(rows)
assert all(sum(r) == 56 for r in c)
assert all(c[i][j] == c[j][i] for i in range(55) for j in range(55))
trace = sum(c[i][i] for i in range(55))
sq = sum(x*x for row in c for x in row)
assert trace <= 392 and sq >= minimum
print("Latin control, exceptional rows", bad, "trace", trace, "squared mass", sq)
# Five rotating shifts agree with the same f on 51 rows including the identity.
# Any competing f giving 52 rigid rows would share at least 47 rigid rows.
assert exceptional(build([0, 1, 2, 4, 5])[0]) is None
print("five exceptional rows, all 126 groups exhausted, no four-row repair")
eps = Fraction(1, 570)
tail = sum(comb(11, j)*2**(11-j)*eps**j for j in range(2, 12))
assert 520*eps + tail < Fraction(9992, 10000)
print("eleven-cell determinant remainder bound passed")

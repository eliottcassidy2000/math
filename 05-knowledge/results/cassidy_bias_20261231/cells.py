"""Check every affine margin for the moving harmonic scale."""
from fractions import Fraction as Q


def delta(t):
    return min((Q(21, 2)-5*t)/56, (Q(3, 2)-t)/4)


# 10.5-5t = 21-14t
change = Q(7, 6)
assert (Q(21, 2)-5*change)/56 == (Q(3, 2)-change)/4
rows = []
for t in [Q(1), change, Q(3, 2)]:
    d = delta(t)
    for x in [0, d]:
        s, top = d-x, t+x
        b = (top+7*s)/3
        a = 1-b
        row = (Q(5, 8)-6*s, a-4*s, Q(5, 2)-5*s-3*b, 1-9*s,
               Q(1, 2)-4*s, Q(3, 2)-top-4*s, Q(3, 2)-top-14*s+2*a)
        assert min(row) >= 0
        rows.append(row)
print("Minima over the two polygons", *map(min, zip(*rows)))
assert delta(Q(103, 100)) == Q(107, 1120)
assert delta(Q(41, 40)) == Q(43, 448)
for t in (Q(1), Q(41, 40), Q(103, 100), change, Q(3, 2)):
    # j^6 = T sqrt(X), H/T = T/j
    h = t-(t+Q(1, 2))/6
    print("t, delta, row exponent, resolution exponent", t, delta(t), h-delta(t), h-Q(1, 2))
    if t == Q(41, 40):
        assert h-delta(t) == Q(907, 1344)
        assert h-Q(1, 2) == Q(13, 48)
        assert Q(1, 2)-delta(t) == Q(181, 448)
        print("Fraction allowed at height X^(1/80)", -Q(1, 40))
        print("Number of resolution lengths allowed at that height", Q(1, 2)-delta(t)-Q(1, 40))

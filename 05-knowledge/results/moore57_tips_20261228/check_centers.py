"""Integer bounds for restricted star centers, no search over exteriors."""
from fractions import Fraction
from math import ceil


def balanced(count, mass):
    if not count:
        assert not mass
        return 0
    a, r = divmod(mass, count)
    return count * a * a + (2 * a + 1) * r


def continuous(e):
    return ceil(Fraction(2968 * 848 * e, 848 * e + 225 * (224 - e)))


def margin(e, b):
    lower = 53 * 53 * e + balanced(224 - e, 4 * b - 53 * e)
    # Among all integer lists d of sum 52b, minimize sum d^2 + sum_inside d.
    # The linear term is fixed after choosing the inside sum. Relax 0 <= d <= 52.
    terms = min(balanced(b, a) + a + balanced(2968 - b, 52*b - a)
                for a in range(52*b + 1))
    return 56*b + b*b - balanced(53, b) - terms - lower


assert 52 * 6 // 46 == 6
assert 208 - 3 * 58 == 34
hits = [s + ceil(Fraction(s * 34**2, 34 + (s-1)*(s-47))) for s in range(47, 53)]
print("overlap sizes 47 through 52, centers at least", hits)
assert min(hits) == 260
for defect, start, last, limit in [(2, 72, 74, 1908), (3, 148, 151, 2627)]:
    for e in range(start, last + 1):
        low, high = continuous(e), 53 * (e // defect)
        print("missing", e, "lower", low, "upper", high)
        for b in range(low, min(high, limit) + 1):
            gap = margin(e, b)
            print("  centers", b, "margin", gap)
            assert gap < 0 or b == limit
    assert all(continuous(e) > limit for e in range(last, 225))

b, e = 1908, 72
assert 4*b - 53*e == 25*152 + 16
assert 52*b - 33*b - 34*(2968-b) == 212
assert (56*b + b*b - 53*36**2 - (68*52*b - 33*34*b - 34**2*(2968-b))
        - 53**2*e - (51*(4*b - 53*e) - 25*26*152)) == 8

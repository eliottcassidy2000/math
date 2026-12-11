"""Compare the rational feed criterion with every rounding choice in a finite period."""
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import lcm


def valuation(value):
    return (value & -value).bit_length() - 1


def changes_every_heap_xor(increments):
    positive = [valuation(c) for c in increments if c]
    return bool(positive) and positive.count(min(positive)) % 2 == 1


def robust(feeds):
    whole = [int(x) for x in feeds if x > 0 and x.denominator == 1]
    fractional = [x for x in feeds if x.denominator > 1]
    if not fractional:
        return changes_every_heap_xor(whole)
    if len(fractional) > 1:
        return False
    value, = fractional
    if not whole:
        return value >= 1
    beta = valuation(value.numerator)
    gamma = valuation(value.denominator)
    nu = min(map(valuation, whole))
    count = sum(valuation(x) == nu for x in whole)
    b = value.denominator
    if count % 2:
        return beta != gamma+nu and (1 << min(beta, gamma+nu)) >= b
    return beta < gamma+nu+1 and (1 << beta) >= b


def replay(feeds):
    # For a false row with one fractional input the Bezout proof gives an odd witness.
    # Sweep the odd inputs modulo twice the common denominator and the needed heap power.
    whole = [int(x) for x in feeds if x > 0 and x.denominator == 1]
    nu = min(map(valuation, whole)) if whole else 0
    period = lcm(*(x.denominator for x in feeds)) << (nu+2)
    # Also exercise even run lengths. The uniform assertion is proved in the note.
    for k in range(1, 2*period+1):
        options = []
        for x in feeds:
            y = k*x
            lo = y.numerator // y.denominator
            options.append((lo,) if y.denominator == 1 else (lo, lo+1))
        if any(not changes_every_heap_xor(v) for v in product(*options)):
            return False
    return True


if __name__ == '__main__':
    cases = 0
    choices = sorted({Fraction(n, d) for d in range(1, 6) for n in range(0, 11)})
    for x in choices:
        for whole in combinations_with_replacement((0, 1, 2, 3, 4, 8), 2):
            feeds = [x, *(Fraction(c) for c in whole)]
            assert robust(feeds) == replay(feeds), feeds
            cases += 1
    for x, y in combinations_with_replacement([x for x in choices if x.denominator > 1], 2):
        for c in (0, 1, 2):
            feeds = [x, y, Fraction(c)]
            assert robust(feeds) == replay(feeds), feeds
            cases += 1
    print('rational feed patterns', cases)
    for feeds in [(Fraction(8,3), Fraction(4)), (Fraction(4,3), Fraction(4), Fraction(4)),
                  (Fraction(4,3), Fraction(2))]:
        print(feeds, robust(feeds))

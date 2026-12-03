"""Certified bit floors from crossing matchings, repeated insertions and one odd cycle length."""
from fractions import Fraction
from math import comb, factorial

PRECISION = 96


def downward(p, q=1, exponent=0):
    """Return a positive dyadic lower bound for 2**exponent * p/q."""
    shift = PRECISION + q.bit_length() - p.bit_length()
    if shift >= 0:
        return (p << shift) // q, exponent-shift
    return p // (q << (-shift)), exponent-shift


def times(x, y):
    return downward(x[0]*y[0], exponent=x[1]+y[1])


def certified_floor(terms, power):
    value = (1, 0)
    for p, q, e in terms:
        factor = downward(p, q)
        while e:
            if e & 1:
                value = times(value, factor)
            factor = times(factor, factor)
            e //= 2
    mantissa, exp = value
    assert mantissa & (mantissa-1)
    return (mantissa.bit_length()-1+exp)//power


def matching_bank(grid):
    if grid:
        return [(27**27, 28**26, 1568)]
    m, q = 1547, 78
    loss = Fraction(303, 5)
    alpha = Fraction(156)/(156-loss)
    x = loss/(2*(q-1))
    beta = 1-x+x*x/2-x**3/6
    return [(22**22, 23**21, m), (77**77, 78**76, 2*q),
            (alpha.numerator, alpha.denominator, 156),
            (beta.numerator, beta.denominator, 1), (1, factorial(q), 2)]


def check(grid, one_cycle, protected, removed, budget):
    m, degree = (1568, 27) if grid else (1547, 56)
    pool = m-int(one_cycle)-2*protected
    r = m-int(one_cycle)-removed
    if one_cycle:
        b, forbidden = r-227, 52812-r
        choices = protected-58
        orders = [(factorial(r-1), 1, 1), (r-57, 57, 1)]
    elif grid:
        b, forbidden = r-110, 27*r+1
        choices = protected-58
        orders = [(factorial(r), 1, 1)]
    else:
        b, forbidden = r-238, 52929
        choices = protected-60
        orders = [(factorial(r), 1, 1)]
    mean = removed + Fraction(degree*removed*(removed-1), pool-1)
    share = 1-mean/(budget*removed+1)
    assert r>0 and choices>0 and share>0
    terms = matching_bank(grid) + orders + [
        (b, b+1, forbidden), (comb(pool, removed), 1, 1),
        (share.numerator, share.denominator, 1), (choices, 1, 2*removed)]
    terms = [(p, q, e*budget) for p, q, e in terms]
    terms.append((1, factorial(budget), removed))
    return certified_floor(terms, budget)


if __name__ == "__main__":
    floors = (check(False, False, 370, 561, 40),
              check(True, False, 352, 703, 23),
              check(False, True, 369, 562, 40))
    assert floors == (20961, 22308, 20957), floors
    print("Uniform path, selected path, uniform length-3093 cycles, strict bit floors:", floors)

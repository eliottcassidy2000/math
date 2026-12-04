"""Two ternary forms sharing the same singleton congruence. Integer checks."""
from fractions import Fraction
from math import prod

FORMS = ((29, 33, 49), (33, 37, 41))
PORT = 48


def octa(x):
    return (2*x**3 + x)//3


def baseline(form, t):
    return 2*sum(octa(a*t) for a in form)


def squareclass_mark(value):
    """Class of the prime-to-two part and parity of its valuation."""
    if value % 8 in (1, 3, 5):
        return 0, value % 8
    if value % 4 == 2:
        return 1, (value//2) % 8
    return None


def zero_branch():
    form = FORMS[1]
    assert prod(form) % 5 == 1
    bound = 0
    for odd in range(1,16,2):
        marks = []
        for j in range(80):
            marks.append(squareclass_mark(odd*j) if (3*j)%5 in (1,4) else None)
        for start in range(80):
            seen = set()
            for width in range(1,81):
                mark = marks[(start+width-1) % 80]
                if mark is not None:
                    seen.add(mark)
                if len(seen) >= 2:
                    bound = max(bound, width)
                    break
            else:
                raise AssertionError("No pair of classes")
    assert bound == 14
    u = 4*bound
    assert 3*69**3 > 4*sum(a**3 for a in form)+2*u**3+12+2*sum(form)+u
    assert 3*70**3 < 4*sum(a**3 for a in form)+12*min(form)**3
    ratio = Fraction(5**28,2**65)
    assert 1 < ratio < Fraction(70,69) and ratio**72 > 2
    assert 892520//3 > 65*72 + 4 + 7 + 3
    assert Fraction(2*892520,3)-10 > 595000
    print('Zero class modulo 5: 14 consecutive ports suffice, cutoff exp(892520).')


def run():
    assert [sum(form) for form in FORMS] == [111, 111]
    assert [prod(form) % 4 for form in FORMS] == [1, 1]
    assert 4*(sum(a**3 for a in FORMS[0])-sum(a**3 for a in FORMS[1])) == 3*29952
    assert 29952 % 16 == 0
    for form in FORMS:
        # O(u) <= O(48T); m > T^2 even with T=1 in the linear error.
        assert 3*68**3 > 4*sum(a**3 for a in form)+2*PORT**3+12+2*sum(form)+PORT
        assert 3*69**3 < 4*sum(a**3 for a in form)+12*min(form)**3
    for n,t in ((2,1),(3,4)):
        good = [{u for u in range(5) if prod(form)*(n-baseline(form,t)-octa(u))%5
                 in {(4*t)%5,(-4*t)%5}} for form in FORMS]
        assert set.union(*good) == set(range(5))
        print(f'N={n}, T={t} modulo 5: admissible port classes', good)
    ratio = Fraction(3**212,2**336)
    assert 1 < ratio < Fraction(69,68) and ratio**400 > 16
    assert pow(3,212,5) == pow(2,336,5)
    assert 69 < 2**7
    assert 938570//3 > 336*400+7+4
    assert Fraction(2*938570,3)-2*5 > 625700
    # e^5 > 69 from the first six terms of its Taylor series.
    assert 1+5+Fraction(25,2)+Fraction(125,6)+Fraction(625,24)+Fraction(3125,120)>69
    print('Uniform upper cutoff exp(938570).')
    zero_branch()
    f=FORMS[1]
    r=prod(f)
    lo,hi=281171,351096
    assert 3*lo>4*sum(a**3 for a in f)+2*48**3+2*sum(f)+48+12
    assert 3*hi<=4*sum(a**3 for a in f)+12*min(f)**3
    q=Fraction(5**22,2**51)
    assert 1<q and q**3*lo<hi and q**13>2
    assert Fraction(2*892520,3)-2*5>595000 and hi<71**3
    assert 892520//3 > 13*51+4+7+3
    for u in (1,4):
        assert (octa(u)-u)%5==0 and (6*u*u+1)%5!=0
        step=-4*r*pow(3,-1,5)*(6*u*u+1)%5
        assert step in (1,4)
        assert all(any((m+j*step)%5 in (1,4) for j in range(3)) for m in range(5))


if __name__ == '__main__':
    run()

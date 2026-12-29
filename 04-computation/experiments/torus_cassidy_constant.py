"""Rational enclosures for the 80-level convention and integer grid tests."""
from fractions import Fraction as Q
from math import factorial, isqrt
from torus_jacobi_tower import atan_pair, intervals, SCALE, jacobi


def cut(x, places=45):
    return x.numerator * 10**places // x.denominator


def show(label, pair, places=45):
    lo, hi = pair
    assert lo <= hi and cut(lo, places) == cut(hi, places)
    a, b = divmod(cut(lo, places), 10**places)
    print(label, f"{a}.{b:0{places}d}")


def eligible(k):
    return k >= 3 and (k % 6 == 1 or k % 12 == 3)


def truncation(m, lo, hi):
    def sums(t):
        s = Q(1)
        top, bot = 0, 1
        for k in range(1, m+1):
            s = s*t/k
            bot += s
            if eligible(k):
                top += 4*s
        return top, bot
    a, b = sums(lo)
    c, d = sums(hi)
    return a/d, c/b


def return_comparison(dl, dh, cl, ch):
    # Outward endpoints from cassidy_tournament_20261229/angle.out
    tr = Q("80.038869511343548451151434908999")
    ti = Q("80.038863588846908930948499945830")
    unit = Q(1, 10**30)
    ul, uh = (1-dh)/(ti+unit), (1-dl)/ti
    assert Q(".01245568") < ul < uh < Q(".01245570")
    v = Q(cut(80*cl, 30), 10**30)
    assert cut(80*cl, 30) == cut(80*ch, 30)
    x, y = 1-80/tr, 1-80/v
    err = Q(1, 10**31)
    assert 80*unit/80**2 < err

    def accept(j, z):
        dist = abs(j*z-round(j*z))
        if dist+j*err < ul:
            return True
        assert dist-j*err > uh
        return False

    for z in (x, y):
        assert all(accept(j, z) for j in range(1, 26))
        assert not accept(26, z)
    assert next(j for j in range(1, 6204) if accept(j, x) != accept(j, y)) == 6203
    assert accept(6203, x) and not accept(6203, y)
    print("last consecutive, first disagreement", 25, 6203)
    W, H = 10**11, 316228
    assert H**2 > W
    for z, other, q in ((x, y, 90711621345935), (y, x, 30858073592295)):
        assert abs(q*z-round(q*z))+q*err < Q(1, 10**14)
        r = q*other % 1
        u, d = r.numerator, r.denominator
        best, at = min((h*min(h*u % d, -h*u % d), h) for h in range(1, H+1))
        lower = Q(best, d)-H**2*q*err
        assert lower > Q(3, 1000)
        print("multiplier, minimizing index, certified lower > .003", q, at)
    p, s = 2*ul, 2*uh
    show("acceptance density", (p, s), 24)
    margin = Q(2, 3*W)
    low, high = 2*p*(1-p)-margin, 2*s*(1-s)+margin
    assert Q(".04858159995") < low < high < Q(".04858159998")
    print("disagreement density in (.04858159995, .04858159998)")
    return accept, x, y


def angle():
    a, b = atan_pair(5)
    c, d = atan_pair(239)
    p, q = 16*a-4*d, 16*b-4*c
    assert 3 < p < q < Q(22, 7)
    p = Q(cut(p, 58), 10**58)
    q = Q(cut(q, 58)+1, 10**58)
    for n in range(5, 83, 2):
        assert (jacobi(3, n) != 1 and jacobi(-3, n) != 1) == eligible(n-2)
    lo, hi = truncation(80, p, q)
    assert Q(1, 2) < lo < hi < 1
    v, w = hi*(1-hi), lo*(1-lo)
    cl, ch = 1/(1-v/(2*q)), 1/(1-w/(2*p))
    show("rho80", (lo, hi))
    show("variance", (v, w))
    show("variance normalization", (cl, ch))
    show("variance turn", (80*cl, 80*ch))
    show("hyperbolic turn", (80/(1+w/(2*p)), 80/(1+v/(2*q))))
    assert cut(80*cl, 5) == cut(80*ch, 5) == 8003887
    assert sum(p**k/factorial(k) for k in range(13)) > 23
    tail = 4*q**81/(23*factorial(81)*(1-q/82))
    assert tail < Q(6, 10**82) and 16*tail < Q(1, 10**80)
    print("turn error to infinite analogue < 10^-80")
    weights, extra = intervals()
    left, right = zip(*(weights[n] for n in weights if eligible(n-2)))
    dl = 1-Q(sum(right)+extra, SCALE)
    dh = 1-Q(sum(left), SCALE)
    assert dl <= 1-lo+tail and 1-hi-tail <= dh
    show("1-rho", (dl, dh), 38)
    return dl, dh, return_comparison(dl, dh, cl, ch)


def disk(x):
    r = isqrt(x)
    return 1+4*r+4*sum(isqrt(x-i*i) for i in range(1, r+1))


def divisor(x):
    r = isqrt(x)
    return 2*sum(x//i for i in range(1, r+1))-r*r


def shell(n):
    return disk(n)-disk(n-1), divisor(n)-divisor(n-1)


def grid(j, delta, t):
    # floor(t*(delta*j)^(4/3)) via exact cubing
    r = (delta*j)**4*t**3
    n = r.numerator // r.denominator
    lo, hi = 0, 1 << ((n.bit_length()+2)//3)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid**3 <= n:
            lo = mid
        else:
            hi = mid
    assert lo**3 <= r < (lo+1)**3
    return lo


def switch_test():
    def totals(x):
        signed = unsigned = 0
        for d in range(1, x+1, 2):
            for m, sign in ((1, 1), (5, 1), (7, -1), (35, -1)):
                if (m*d) % 12 in {3, 5, 9}:
                    signed += sign*(x//d)
                    unsigned += x//d
        return signed, unsigned
    for n in range(1, 257):
        assert 4*totals(3*n)[0]+2 == disk(3*n)+disk(n)
        assert totals(6*n)[1] == (divisor(6*n)-divisor(3*n)
                                  +3*divisor(2*n)-3*divisor(n))
    print("switch tests at all positive integers through", 256)


def test_grid(dl, dh, gates):
    accept, z, other = gates
    assert 80*2000 == 20**4 and 20**3 == 8000
    assert shell(80) == (8, 10) and shell(2000) == (16, 20)
    assert shell(25) == (12, 3)
    for n in range(1, 63):
        assert disk(n) == sum(a*a+b*b <= n for a in range(-8, 9)
                              for b in range(-8, 9))
        assert divisor(n) == sum(n//a for a in range(1, n+1))
    print("j, gates, floors at 1/80/2000/160000, disk filter, divisor filter")
    for j in (327, 2059, 6203, 8000, 18533, 205917):
        xs = [grid(j, dl, t) for t in (1, 80, 2000, 160000)]
        assert xs == [grid(j, dh, t) for t in (1, 80, 2000, 160000)]
        assert xs[-1] == grid(8000*j, dl, 1)

        def filtered(fun):
            return sum(c*fun(x) for x, c in zip(xs, (160000, -2000, -80, 1)))

        print(j, (accept(j, z), accept(j, other)), xs, filtered(disk), filtered(divisor))


if __name__ == "__main__":
    test_grid(*angle())
    switch_test()

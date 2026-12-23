"""Exact interval bound for matched 3->5 replacement counts. Python 3 only."""
from bisect import bisect_left
from fractions import Fraction
from math import isqrt

D = 12
P = 2**D
Q = 10**9
SCALE = Q*P
A = [(55676, 56095)]
B = [(5832, 6251), (87228, 87657)]


def margins():
    # r0, smallest two integer offsets after scaling by 96 and 160.
    for (r, a, b), (low, high) in zip([(1, 11, 18), (2, 11, 19), (1, 74, 115)], A+B):
        u, v = Fraction(a, 96), Fraction(b, 160)
        lo, hi = Fraction(low, 100000), Fraction(high, 100000)
        assert (r+u)*(r+v) > (r-r%2+2*lo)**2
        assert Fraction(r%2, 2)+(Fraction(a+1,96)+Fraction(b+1,160))/4 < hi


def maximal_hit(holes, square, denom):
    # h=(43/1000)*sqrt(square)/denom, rounded up and down in units 1/Q.
    lower = isqrt(square*(43*10**6)**2)//denom
    upper = lower+1
    length = (P-1)*upper
    assert length < SCALE
    parts = []
    for j in range(D):
        unit = SCALE//(2**j*100000)
        assert unit*2**j*100000 == SCALE
        for a,b in holes:
            assert a*unit > upper  # no interval beyond the two periods meets [0,2]
            for k in range(2 << j):
                parts.append(((100000*k+a)*unit-upper,(100000*k+b)*unit))

    left, right = [], []
    for a,b in sorted(parts):
        if not left or right[-1] < a:
            left.append(a)
            right.append(b)
        else:
            right[-1] = max(right[-1], b)
    sums = [0]
    for a,b in zip(left,right):
        sums.append(sums[-1]+b-a)

    def mass(x):
        n = bisect_left(left,x)
        return sums[n]-max(0,right[n-1]-x) if n else 0

    # A maximum occurs at a left endpoint or one window length before a right endpoint.
    starts = [0, SCALE]+left+[b-length for b in right]
    worst = max(mass(x+length)-mass(x) for x in starts if 0 <= x <= SCALE)
    return Fraction(worst,(P-1)*lower)


def main():
    margins()
    bounds = [181, 166, 286, 302]
    for params, bound in zip([(A,1,1),(A,2,1),(B,7,2),(B,14,2)], bounds):
        value = maximal_hit(*params)
        print(params[1:], value, '<', bound, '/1000')
        assert value < Fraction(bound, 1000)
    keep = Fraction(1000-sum(bounds),1000)*(P-1)
    print("Remaining length in child units at least", keep)
    assert keep > 256 and 256**3 == P**2


if __name__ == '__main__':
    main()

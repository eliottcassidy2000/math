"""Check rational norm lifts giving five tetrahedra on the Selfridge orbit."""
from argparse import ArgumentParser
from bisect import bisect_right
from fractions import Fraction as F
from itertools import combinations, count
from math import gcd, isqrt, lcm


COEFFICIENT = 78557
PROGRESSIONS = [(18, 54), (237, 1458), (6102, 13122), (93, 108),
                (103, 122868), (50, 720), (80, 11130), (90, 157140)]


def tetra(s):
    return (s**3-s) / 6 if isinstance(s, F) else (s**3-s)//6


def crt(left, right):
    if left is None or right is None:
        return None
    a, m = left
    b, n = right
    g = gcd(m, n)
    if (b-a) % g:
        return None
    modulus = lcm(m, n)
    step = ((b-a)//g) * pow(m//g, -1, n//g)
    return (a + m*step) % modulus, modulus


def linear_class(a, b, modulus):
    g = gcd(a, modulus)
    if b % g:
        return None
    modulus //= g
    return (-b//g * pow(a//g, -1, modulus)) % modulus, modulus


def prime_divisors(n):
    result = []
    for p in range(2, isqrt(n)+1):
        if n % p:
            continue
        result.append(p)
        while n % p == 0:
            n //= p
    if n > 1:
        result.append(n)
    return result


def order_is(q, period):
    return (pow(2, period, q) == 1
            and all(pow(2, period//p, q) != 1 for p in prime_divisors(period)))


def check_frames():
    # r, u, v, c, each deviation's affine numerator and denominator, first k and gap
    rows = [
        (1, 18, 100, 10, (475817, 23194, 61443), (4900439, -3266, 102405), 34, 40956),
        (5, 121, 315, 8, (15998, 1038, 1067), (24583, -20, 291), 15, 240),
        (5, 121, 315, 8, (3907163, 57438, 65318), (1362319, -4754, 17814), 25, 3710),
        (3, 27, 222, 17, (409920385, -29386316, 33588594),
         (218389432, -461, 5598099), 29, 52380),
    ]
    for r, u, v, c, x, y, first, period in rows:
        K = COEFFICIENT*2**r
        q = 24*K - u**3 - v**3 - 4*c**3
        p = u+v-11*c
        X, B = F(x[0],x[2]), F(x[1],x[2])
        Y, C = F(y[0],y[2]), F(y[1],y[2])
        assert u*X*X + v*Y*Y == F(q,12)
        assert 2*(u*X*B + v*Y*C) == -2*c*c
        assert u*B*B + v*C*C == F(p,3)
        m = 2**first
        denominator = lcm(X.denominator, Y.denominator)
        while denominator % 2 == 0:
            assert m % 2 == 0
            m //= 2
            denominator //= 2
        assert order_is(denominator, period)
        m = 2**first
        xx, yy = X*m+B, Y*m+C
        assert xx.denominator == yy.denominator == 1
        assert 2*abs(X) < u and 2*abs(Y) < v
        centers = [u*m//2+xx, u*m//2-xx, v*m//2+yy, v*m//2-yy, c*m+2]
        assert min(centers) >= 2
        assert sum(map(tetra, centers)) == K*m**3+1
        assert (r+3*first, 3*period) in PROGRESSIONS


def frames(K):
    for u in count(1):
        if 2*u**3 > 24*K:
            break
        for v in count(u):
            if u**3+v**3 > 24*K:
                break
            for c in range((u+v)//11 + 1):
                p = u+v-11*c
                q = 24*K-u**3-v**3-4*c**3
                d = u*v*(p*q-36*c**4)
                if p >= 0 and q >= 0 and d >= 0 and isqrt(d)**2 == d:
                    yield u,v,c


def check_rotations():
    rows = [
        (1, 0, 1, 5, 27, 5, 18), (95, 26, 243, 577, 729, 78, 486),
        (95, -26, 243, 4361, 6561, 2033, 4374), (-29, 4, 45, 19, 135, 30, 36),
    ]
    for a,b,d,root,q,first,period in rows:
        assert a*a+74*b*b == d*d
        # x' must be a multiple of three, y' integral.
        x_class = linear_class(782*a+37*229*b, 5*a-74*b, 27*d)
        y_class = linear_class(2*782*b-229*a, 10*b+2*a, 9*d)
        assert crt(x_class, y_class) == (root,q)
        assert pow(2,first,q) == root and order_is(q,period)
        assert (3*(first+1),3*period) in PROGRESSIONS
        t = 2**first
        x,y = F(782*t+5,9), F(2-229*t,9)
        X,Y = (a*x-37*b*y)/(3*d), (2*b*x+a*y)/d
        assert X.denominator == Y.denominator == 1
        m = 2*t
        centers = (27*m+X,27*m-X,111*t+Y,111*t-Y,13*m+2)
        assert min(centers) >= 2 and sum(map(tetra, centers)) == COEFFICIENT*m**3+1


def norm_numerator(t):
    return 351485*t*t - 2028*t + 22


def check_obstructions():
    assert list(frames(COEFFICIENT)) == [(5,67,6),(12,90,6),(52,120,11),(54,111,13),(78,96,6)]
    assert list(frames(4*COEFFICIENT)) == [(57,121,14),(60,100,14)]
    assert all((5*x*x+67*y*y) % 8 != 2 for x in range(8) for y in range(8))
    assert 13*13+74 == 3**5
    assert not any(isqrt(3**k-74*b*b)**2 == 3**k-74*b*b
                   for k in range(1,5) for b in range(1,isqrt(3**k//74)+1))
    assert order_is(81,54)
    attainable = set()
    for k in range(54):
        f = norm_numerator(pow(2,k,81))
        if f % 9 == 0 and (f//9 % 3 == 1 or f % 81 == 0):
            attainable.add(3*(k+1)%162)
    assert attainable == {18,39,72,75,93,108,126,147}
    n = norm_numerator(2**12)//9
    assert n == 655214606566
    for x in range(isqrt(n//18)+1):
        rem = n-18*x*x
        assert rem%37 or 37*isqrt(rem//37)**2 != rem


def check_coverage():
    density = F()
    for k in range(1,len(PROGRESSIONS)+1):
        for subset in combinations(PROGRESSIONS,k):
            combined = (0,1)
            for entry in subset:
                combined = crt(combined,entry)
            if combined:
                density += F((-1)**(k+1),combined[1])
    assert density == F(967961132939,32233833719640)
    met = [e for e in range(54) if any(crt((e,54),entry) for entry in PROGRESSIONS)]
    assert met == [0,2,8,13,14,18,20,21,26,31,32,36,38,39,44,49,50]


def seven_term_prefix():
    # Seek explicit five-term witnesses. Failure of this bounded search would
    # not imply nonrepresentation. Its successes are checked by exact sums.
    limit = COEFFICIENT*2**26+1
    values = []
    for s in count(1):
        value = tetra(s)
        if value > limit:
            break
        values.append(value)
    pairs = {}
    for a in range(1,180):
        for b in range(a,180):
            pairs.setdefault(tetra(a)+tetra(b),(a,b))

    def find_witness(target):
        largest = bisect_right(values,target)
        for first in range(largest,max(0,largest-20),-1):
            rem = target-tetra(first)
            second_bound = bisect_right(values,rem)
            for second in range(second_bound,max(0,second_bound-20),-1):
                rest = rem-tetra(second)
                for third in range(bisect_right(values,rest),0,-1):
                    pair = pairs.get(rest-tetra(third))
                    if pair is not None:
                        return first,second,third,*pair

    for e in range(27):
        target = COEFFICIENT*2**e+1
        centers = find_witness(target)
        assert centers and sum(map(tetra,centers)) == target


def seven_term_tail():
    for r,d,first in ((0,F(4621,128),9),(2,F(64),4)):
        K = COEFFICIENT*2**r
        coefficient = K/d-d*d
        assert coefficient == (2176-d*d if r == 0 else F(13021,16))
        assert 0 < coefficient < d*d
        assert (d*d-coefficient)*4**first > 1
        for k in range(first,first+12):
            m = 2**k
            R = coefficient*m*m+1
            assert (d*m).denominator == R.denominator == 1 and R % 8 == 1
            assert (d*m)**3-d*m+d*m*R == K*m**3
    for k in range(2,20):
        m = 2**k
        R,rem = divmod(2303*m*m+4,3)
        assert rem == 0 and R%8 == 4 and R < (34*m)**2
        assert sum((w*m)**3-w*m for w in (34,34,68))+3*34*m*R == 3*2*COEFFICIENT*m**3


CANDIDATE_COUNTS = (
    18, 71, 493, 306, 396, 2314, 986, 1216, 4453,
    1912, 1707, 9381, 1919, 4889, 11695, 4984, 4207, 21858,
    5940, 7898, 30596, 8648, 7535, 37885, 9495, 9325, 39179,
)


def check_affine_denominator(denominator):
    from pollock_ternary_dimensions import five_cube_slopes, possible_offsets

    odd_part = denominator
    while odd_part % 2 == 0:
        odd_part //= 2
    phase = 1 % odd_part
    phases = []
    while phase not in phases:
        phases.append(phase)
        phase = 2*phase % odd_part
    # Replacing m by (denominator/odd_part)*z moves its two-part into K.
    # The leading integer slope target simplifies to 6*K*denominator**3.
    candidate_count = 0
    accepted = []
    for slopes in five_cube_slopes(6*COEFFICIENT*denominator**3):
        candidate_count += 1
        if any(possible_offsets(slopes, odd_part, h) for h in phases):
            accepted.append(slopes)
    assert candidate_count == CANDIDATE_COUNTS[denominator-1]
    assert accepted == ([(338, 351, 1120, 1155, 1842)] if denominator == 27 else [])
    print(f"Denominator {denominator}: {candidate_count} candidate slopes, {len(accepted)} accepted.",
          flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    census = parser.add_mutually_exclusive_group()
    census.add_argument("--denominator-census", action="store_true", help="verify every common denominator from 1 to 27")
    census.add_argument("--denominator", type=int, choices=range(1,28), help="verify one common denominator")
    options = parser.parse_args()
    if options.denominator_census:
        for denominator in range(1,28):
            check_affine_denominator(denominator)
    elif options.denominator:
        check_affine_denominator(options.denominator)
    seven_term_prefix()
    seven_term_tail()
    check_frames()
    check_rotations()
    check_obstructions()
    check_coverage()
    print("Verified the all-exponent seven-term reduction and finite prefix, eight five-term progressions, 17 coarse classes, and norm obstructions.")

"""Reproduce six exact grid escapes by certified register arithmetic.

Requires Python 3.10+ and PARI/GP with primecert. No enumeration of paths.
"""
from fractions import Fraction
from functools import reduce
from itertools import product
from math import gcd
from subprocess import run

M = 1597**2
K = 189*M
Q = 25366448111847648
C = (65, 976, 206, 570, 28, 52, 40)
FULL = (65, 976, 911, 0, 65, 0, 846)


def join(u, v):
    g, f, p, r, s, t, e = u
    h, l, x, y, z, w, j = v
    return (g*h, f*l, p*l+g*x, r*h+f*y, g*z, t*h,
            h*e+g*j+p*(l-h-y)+s*(h-w))


def word(k, z):
    assert 0 <= z < 2**k
    bits = [(z >> i) & 1 for i in range(k)]
    return reduce(join, [(1, 2, 1-x, x, 1-x, x, 0) for x in bits])


def port(*parts):
    g, f, p, r, s, t, e = reduce(join, parts)
    return 29*g+62*p-13*e, 49*f+13*(g+r)


def square(prefix, paid):
    block = (join(C, word(8, 15)), join(word(8, 234), FULL))
    assert word(8, 15)[5] == 1
    assert block[0] == (65, 249856, 53711, 15210, 65, 52, 50390)
    assert block[1] == (65, 249856, 164879, 15210, 65, 0, 154674)
    pre = word(76, prefix)
    g, z = (137510028426, 2199178150376) if paid else (137453989856, 2199076275974)
    gap, suffix = word(38, g), word(42, z)
    assert pre[4] == gap[4] == 0 and gap[5] == suffix[5] == 0
    points = []
    for i, j in product(range(2), repeat=2):
        n = 14*(2-i-j) if paid else 0
        bank = [C]*(28*paid-n)+[C[:-1]+(42,)]*n
        points.append(port(pre, block[i], gap, block[j], *bank, suffix))
    assert len({v for b, v in points}) == 1
    s = K if paid else K//27
    assert all(b % s == 1 for b, v in points)
    b, v = points[1]
    assert gcd(b, v) == 1 and v % M == 1 and v % 27 == 2 and v % 7 == 1
    assert b % K == 1 and v % 2 == 1 and 50*v < 100*b < 53*v
    lo, mid, hi, top = [r for r, _ in points]
    assert lo < mid < hi < top and lo+top == mid+hi
    delta, jump = mid-lo, hi-lo
    U = reduce(join, [C]*(28*paid)+[suffix])
    e0 = 104284-28*paid
    assert delta == 65*(111168*port(U)[1]-13*e0*U[0])
    assert jump == 111168*port(gap, block[0], U)[1]-13*e0*65*U[0]
    ratio = Fraction(delta, jump)
    assert 0 < 576*ratio < 1 and gcd(111168, e0) == (576 if paid else 4)
    assert delta % (2*s) == jump % (2*s) == 0
    assert paid or jump % 3 != 0
    es = [(y-b)//(2*s) for y, _ in points]
    assert es[1] == 0 and min(abs(es[t]) for t in (0, 2, 3)) > 0
    assert port(pre, block[0], gap, block[1], *([C]*(28*paid)), word(42, z+1))[1] != v
    print("prefix", prefix, "grid denominator", gcd(111168, e0))
    print("position", ratio)
    print("b", b, "V", v)
    print("errors 00 01 10 11", *es)
    return points, s



def interior():
    # J_i with the extreme comparison reversed, fully tagged
    def guard(i):
        g, f = 1+2**i, 4*2**i+2*(3**i-1)
        return (g, f, f-g, 0, g, 0, f-2*g)

    z = 18448219879493998298
    rest = [word(16, 0), FULL, guard(7), guard(11), *[guard(13)]*4]
    raw = [join(C, word(8, 15)), join(word(8, 234), FULL)]
    start = word(8, 158)
    bottom, top = [port(start, w, *rest, word(65, z)) for w in raw]
    lo, V = bottom
    hi, v1 = top
    assert V == v1 and V & 1
    # The free register determines this candidate completely at length 234.
    mask, rem = divmod(V-49*2**234, 13)
    assert rem == 0 and 0 < mask <= 2**234
    mask -= 1
    b, v2 = port(word(234, mask))
    s = 7*M
    assert V == v2 and gcd(b, V) == gcd(4*V-b, Q*M) == 1
    assert (lo-b) % (2*s) == (hi-b) % (2*s) == 0
    assert (b % M, V % M) == (1783194, 64594)
    assert mask % 256 == 158 and (mask >> 8) % 65536 == 53681
    phase = Fraction(249856*(256*b-134*V), V)
    cell = Fraction(576*(b-lo), hi-lo)
    assert 111707 < phase < 111708 and 300 < cell < 301
    assert port(word(234, mask+1))[1] == V+13
    assert (hi-lo) % 3 == 0  # g of the new tail is a multiple of three.
    assert (lo % 27, b % 27, hi % 27) == (0, 5, 0)
    G0, F0, _, R0, *_ = reduce(join, [start, raw[0], *rest])
    assert F0 % 13 == 2**169 % 13 and F0 % 2**24 == 0
    assert mask == 49*(F0*2**65-2**234)//13 + G0+R0-1 + F0*z
    assert gcd(111168*13*reduce(join, rest)[1], s) == 1
    base = 18446744073698833667
    assert z == base+s*82664937
    t = base+s*25741892
    l, r = [port(start, u, *rest, word(65, t)) for u in raw]
    bad, v = port(word(234, mask-F0*(z-t)))
    assert l[1] == v == r[1] and gcd(bad, v) == 1
    assert (l[0]-bad) % (2*s) == (r[0]-bad) % (2*s) == 0
    assert 300 < Fraction(576*(bad-l[0]), r[0]-l[0]) < 301
    assert gcd(4*v-bad, Q) == 13
    print("interior rejected collision, forced divisor", gcd(4*v-bad, Q))
    print("interior mask", mask, "b", b, "V", V)
    print("phase", phase, "cell", cell)
    print("interior errors", (lo-b)//(2*s), 0, (hi-b)//(2*s))
    return [bottom, (b, V), top], s



def address(words):
    letters = dict(A=(28, 78), B=(30, 82), J=(81152, 219922))
    x, q = 0, 1
    assert len(words) == 8
    for block in words:
        assert ''.join(sorted(block)) == 'ABBJJ'
        for w in block:
            d, scale = letters[w]
            x += q*(d//2)
            q *= scale
    assert q == Q**8 and x % 3**7 == 23
    return x


def exact(data, words, prefix):
    points, s = data
    x = address(words)
    h, v = port(word(76, prefix))
    assert h % 7 == v % 7 == 3 and h % (27*M) == v % (27*M) == 1
    assert gcd(h, v) == 1
    D = 2*h+6*v
    H = h+2*v+2*D*x
    a, c = Q**8*D-H, 2*H
    assert gcd(a, 2*c*13*17*61) == 1 and (a % 7, c % 7) == (1, 4)
    b, V = points[1]
    p = a*b+2*c*V
    assert p % M == (8*Q**8*b+(4*V-b)*H) % M
    for y, w in points:
        e = (y-b)//(2*s)
        assert a*y+2*c*w == p+2*a*s*e
        assert 7*a*y+14*c*w == 7*p+14*a*s*e
    print("prime", p)
    print("digits, mod 864, mod 1597^2", len(str(p)), p % 864, p % M)
    return p, x, D


def certify(numbers):
    # GP builds and checks full prime certificates, including the input label.
    jobs = ['p=%d; z=primecert(p); print(z[1][1]==p && primecertisvalid(z))'
            % p for p in numbers]
    proc = run(['gp', '-q', '-f', '-s', '256M'], input='\n'.join(jobs)+'\n',
               text=True, capture_output=True, check=True)
    assert not proc.stderr, proc.stderr
    assert proc.stdout.split() == ['1']*len(numbers)
    print("PARI/GP exact certificates verified", len(numbers))


if __name__ == '__main__':
    first = square(37885306088706108715710, False)
    head = 'BAJBJ JBAJB ABJBJ AJBBJ JBAJB BBAJJ JBABJ'.split()
    p, x, D = exact(first, head+['BABJJ'], 38190418927132653588158)
    r, y, _ = exact(first, head+['ABBJJ'], 38190418927132653588158)
    b, V = first[0][1]
    assert x % 3**8 == y % 3**8 == 23
    assert y-x == 21*Q**7 and r-p == 42*D*Q**7*(4*V-b)
    assert p % 864 == r % 864 == 383
    second = square(37863517286160830006974, True)
    words = 'ABBJJ BJBJA ABJBJ BJBJA ABJJB JAJBB JBABJ BAJJB'.split()
    s, z, _ = exact(second, words, 38672080869886644452030)
    assert s % M == 23 and z % 3**8 == 2210
    third = interior()
    head = 'AJBJB BJJBA BABJJ AJBJB JBABJ JBJBA JAJBB'.split()
    u, x, D = exact(third, head+['BABJJ'], 38190418927132653588158)
    w, y, _ = exact(third, head+['ABBJJ'], 38190418927132653588158)
    b, V = third[0][1]
    assert x % 3**8 == y % 3**8 == 23
    assert y-x == 21*Q**7 and w-u == 42*D*Q**7*(4*V-b)
    words = 'ABBJJ BJJAB JBBAJ ABJBJ JBAJB JBBAJ BJBJA AJJBB'.split()
    t, z, _ = exact(third, words, 38357383502314372254398)
    assert t % M == 23 and z % 3**8 == 2210
    certify((p, r, s, u, w, t))
